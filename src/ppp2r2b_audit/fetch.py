"""Polite, rate-limited, offline-cacheable HTTP client using httpx."""

from __future__ import annotations

import hashlib
import json
import time
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

import httpx

from ppp2r2b_audit.config import DEFAULT_CACHE_DIR, USER_AGENT


@dataclass
class CacheRecord:
    """Provenance record for a cached remote artifact."""

    cache_relpath: str
    url: str
    method: str
    sha256: str
    size_bytes: int
    fetched_utc: str
    status_code: int


@dataclass
class DataFetcher:
    """Deterministic local-cache HTTP fetcher supporting full offline replay."""

    cache_dir: Path = DEFAULT_CACHE_DIR
    offline: bool = False
    refresh_cache: bool = False
    timeout_seconds: float = 45.0
    max_retries: int = 4
    min_interval_by_host: dict[str, float] = field(
        default_factory=lambda: {
            "eutils.ncbi.nlm.nih.gov": 0.45,
            "gnomad.broadinstitute.org": 1.0,
            "rest.ensembl.org": 0.15,
            "rest.uniprot.org": 0.15,
            "search.rcsb.org": 0.15,
            "data.rcsb.org": 0.15,
            "files.rcsb.org": 0.15,
            "alphafold.ebi.ac.uk": 0.25,
        }
    )
    _last_request_ts: dict[str, float] = field(default_factory=dict, init=False, repr=False)
    _client: httpx.Client | None = field(default=None, init=False, repr=False)
    _manifest: dict[str, dict[str, Any]] = field(default_factory=dict, init=False, repr=False)

    def __post_init__(self) -> None:
        self.cache_dir = Path(self.cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self._load_manifest()

    def __enter__(self) -> DataFetcher:
        return self

    def __exit__(self, *_: object) -> None:
        self.close()

    def close(self) -> None:
        if self._client is not None:
            self._client.close()
            self._client = None

    @property
    def manifest_path(self) -> Path:
        return self.cache_dir / "manifest.json"

    def _load_manifest(self) -> None:
        if self.manifest_path.exists():
            self._manifest = json.loads(self.manifest_path.read_text(encoding="utf-8"))
        else:
            self._manifest = {}

    def _save_manifest(self) -> None:
        ordered = {k: self._manifest[k] for k in sorted(self._manifest)}
        self.manifest_path.write_text(
            json.dumps(ordered, indent=2, sort_keys=False) + "\n",
            encoding="utf-8",
        )

    def _get_client(self) -> httpx.Client:
        if self._client is None:
            self._client = httpx.Client(
                timeout=self.timeout_seconds,
                follow_redirects=True,
                headers={"User-Agent": USER_AGENT},
            )
        return self._client

    def _throttle(self, url: str) -> None:
        host = urlparse(url).netloc
        min_interval = self.min_interval_by_host.get(host, 0.2)
        last_ts = self._last_request_ts.get(host)
        if last_ts is not None:
            elapsed = time.monotonic() - last_ts
            if elapsed < min_interval:
                time.sleep(min_interval - elapsed)
        self._last_request_ts[host] = time.monotonic()

    def _request_bytes(
        self,
        url: str,
        *,
        method: str = "GET",
        headers: dict[str, str] | None = None,
        params: dict[str, Any] | None = None,
        json_body: dict[str, Any] | None = None,
    ) -> tuple[bytes, int]:
        client = self._get_client()
        backoff = 1.0
        last_error: Exception | None = None

        for attempt in range(1, self.max_retries + 1):
            self._throttle(url)
            try:
                response = client.request(
                    method=method,
                    url=url,
                    headers=headers,
                    params=params,
                    json=json_body,
                )
                if response.status_code in {429, 500, 502, 503, 504}:
                    retry_after = response.headers.get("Retry-After")
                    wait_s = (
                        float(retry_after) if retry_after and retry_after.isdigit() else backoff
                    )
                    if attempt < self.max_retries:
                        time.sleep(wait_s)
                        backoff *= 2.0
                        continue
                response.raise_for_status()
                return response.content, response.status_code
            except httpx.HTTPError as exc:
                last_error = exc
                if attempt < self.max_retries:
                    time.sleep(backoff)
                    backoff *= 2.0
                    continue
                raise

        assert last_error is not None
        raise last_error

    def fetch_bytes(
        self,
        relpath: str,
        url: str,
        *,
        method: str = "GET",
        headers: dict[str, str] | None = None,
        params: dict[str, Any] | None = None,
        json_body: dict[str, Any] | None = None,
    ) -> bytes:
        """Fetch raw bytes from cache or remote URL, saving to cache on download."""
        target = self.cache_dir / relpath
        if target.exists() and not self.refresh_cache:
            return target.read_bytes()

        if self.offline:
            raise FileNotFoundError(
                f"Offline mode enabled and cached file is missing: {target} (URL: {url})"
            )

        data, status_code = self._request_bytes(
            url,
            method=method,
            headers=headers,
            params=params,
            json_body=json_body,
        )
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)

        record = CacheRecord(
            cache_relpath=relpath,
            url=url,
            method=method,
            sha256=hashlib.sha256(data).hexdigest(),
            size_bytes=len(data),
            fetched_utc=datetime.now(UTC).isoformat(timespec="seconds"),
            status_code=status_code,
        )
        self._manifest[relpath] = {
            "url": record.url,
            "method": record.method,
            "sha256": record.sha256,
            "size_bytes": record.size_bytes,
            "fetched_utc": record.fetched_utc,
            "status_code": record.status_code,
        }
        self._save_manifest()
        return data

    def fetch_text(
        self,
        relpath: str,
        url: str,
        *,
        method: str = "GET",
        headers: dict[str, str] | None = None,
        params: dict[str, Any] | None = None,
        json_body: dict[str, Any] | None = None,
    ) -> str:
        """Fetch UTF-8 text from cache or remote URL."""
        raw = self.fetch_bytes(
            relpath,
            url,
            method=method,
            headers=headers,
            params=params,
            json_body=json_body,
        )
        return raw.decode("utf-8")

    def fetch_json(
        self,
        relpath: str,
        url: str,
        *,
        method: str = "GET",
        headers: dict[str, str] | None = None,
        params: dict[str, Any] | None = None,
        json_body: dict[str, Any] | None = None,
        empty_response_default: Any | None = None,
    ) -> Any:
        """Fetch JSON payload from cache or remote URL."""
        merged_headers = {"Accept": "application/json"}
        if headers:
            merged_headers.update(headers)
        text = self.fetch_text(
            relpath,
            url,
            method=method,
            headers=merged_headers,
            params=params,
            json_body=json_body,
        )
        if not text.strip():
            if empty_response_default is not None:
                return empty_response_default
            return {}
        return json.loads(text)

    def fetch_optional_json(
        self,
        relpath: str,
        url: str,
        *,
        method: str = "GET",
        headers: dict[str, str] | None = None,
        params: dict[str, Any] | None = None,
        json_body: dict[str, Any] | None = None,
    ) -> Any | None:
        """Fetch JSON returning None if HTTP 404 (cached as a sentinel JSON)."""
        target = self.cache_dir / relpath
        if target.exists() and not self.refresh_cache:
            parsed = json.loads(target.read_text(encoding="utf-8"))
            if isinstance(parsed, dict) and parsed.get("__http_404__") is True:
                return None
            return parsed

        if self.offline:
            raise FileNotFoundError(
                f"Offline mode enabled and cached file is missing: {target} (URL: {url})"
            )

        try:
            return self.fetch_json(
                relpath,
                url,
                method=method,
                headers=headers,
                params=params,
                json_body=json_body,
            )
        except httpx.HTTPStatusError as exc:
            if exc.response.status_code == 404:
                sentinel = {"__http_404__": True, "url": url, "status_code": 404}
                payload = (json.dumps(sentinel, indent=2) + "\n").encode("utf-8")
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(payload)
                self._manifest[relpath] = {
                    "url": url,
                    "method": method,
                    "sha256": hashlib.sha256(payload).hexdigest(),
                    "size_bytes": len(payload),
                    "fetched_utc": datetime.now(UTC).isoformat(timespec="seconds"),
                    "status_code": 404,
                }
                self._save_manifest()
                return None
            raise
