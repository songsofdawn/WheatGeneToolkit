"""Fill missing Chinese gene annotations in the local SQLite database.

The application deliberately does not translate at request time.  This maintenance
script translates each distinct English description once, stores the result in the
database, and can be safely resumed because non-empty Chinese values are skipped by
default.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sqlite3
import time
import uuid
from http.cookiejar import CookieJar
from pathlib import Path
from typing import Iterable
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import HTTPCookieProcessor, Request, build_opener, urlopen


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DATABASE = PROJECT_ROOT / "data" / "db" / "core" / "gene_annotation.db"
TRANSLATE_URL = "https://translate.googleapis.com/translate_a/single"
SOGOU_HOST_URL = "https://fanyi.sogou.com/text"
SOGOU_TRANSLATE_URL = "https://fanyi.sogou.com/api/transpc/text/result"
USER_AGENT = (
    "Mozilla/5.0 (Windows NT 10.0; Win64; x64) "
    "AppleWebKit/537.36 Chrome/140 Safari/537.36"
)


def _chunks(values: list[str], size: int) -> Iterable[list[str]]:
    for start in range(0, len(values), size):
        yield values[start : start + size]


def _translated_text(payload: object) -> str:
    """Return the translated text from a Google Translate JSON response."""
    if not isinstance(payload, list) or not payload or not isinstance(payload[0], list):
        raise ValueError("翻译服务返回了无法识别的数据结构")

    segments = payload[0]
    translated = []
    for segment in segments:
        if not isinstance(segment, list) or not segment or not isinstance(segment[0], str):
            raise ValueError("翻译服务返回了无效的文本片段")
        translated.append(segment[0])
    return "".join(translated)


def _validate_descriptions(descriptions: list[str]) -> None:
    """Ensure newline-delimited batch translation cannot shift result rows."""
    if any("\n" in value or "\r" in value for value in descriptions):
        raise ValueError("英文注释不能包含换行符")


def _split_translations(translated: str, expected_count: int) -> list[str]:
    translations = translated.splitlines()
    if len(translations) != expected_count:
        raise ValueError(
            f"翻译前后词条数量不一致：{expected_count} -> {len(translations)}"
        )
    if any(not value.strip() for value in translations):
        raise ValueError("翻译结果中存在空词条")
    return [value.strip() for value in translations]


def translate_google_batch(
    descriptions: list[str], *, timeout: float = 30.0
) -> list[str]:
    """Translate a batch with Google's public web endpoint."""
    if not descriptions:
        return []
    _validate_descriptions(descriptions)

    body = urlencode(
        {
            "client": "gtx",
            "sl": "en",
            "tl": "zh-CN",
            "dt": "t",
            "q": "\n".join(descriptions),
        }
    ).encode("utf-8")
    request = Request(
        TRANSLATE_URL,
        data=body,
        headers={
            "Content-Type": "application/x-www-form-urlencoded; charset=UTF-8",
            "User-Agent": USER_AGENT,
        },
        method="POST",
    )
    with urlopen(request, timeout=timeout) as response:
        payload = json.loads(response.read().decode("utf-8"))

    return _split_translations(_translated_text(payload), len(descriptions))


def translate_sogou_batch(descriptions: list[str], *, timeout: float = 30.0) -> list[str]:
    """Translate a batch with Sogou's web endpoint as a rate-limit fallback."""
    if not descriptions:
        return []
    _validate_descriptions(descriptions)

    opener = build_opener(HTTPCookieProcessor(CookieJar()))
    host_headers = {"User-Agent": USER_AGENT, "Referer": SOGOU_HOST_URL}
    opener.open(Request(SOGOU_HOST_URL, headers=host_headers), timeout=timeout).close()

    source_text = "\n".join(descriptions)
    source_language = "en"
    target_language = "zh-CHS"
    request_uuid = str(uuid.uuid4())
    signature_source = (
        source_language + target_language + source_text + "109984457"
    )
    body = urlencode(
        {
            "from": source_language,
            "to": target_language,
            "text": source_text,
            "uuid": request_uuid,
            "s": hashlib.md5(signature_source.encode("utf-8")).hexdigest(),
            "client": "pc",
            "fr": "browser_pc",
            "needQc": "1",
        }
    ).encode("utf-8")
    request = Request(
        SOGOU_TRANSLATE_URL,
        data=body,
        headers={**host_headers, "X-Requested-With": "XMLHttpRequest"},
        method="POST",
    )
    with opener.open(request, timeout=timeout) as response:
        payload = json.loads(response.read().decode("utf-8"))
    try:
        translated = payload["data"]["translate"]["dit"]
    except (KeyError, TypeError) as error:
        raise ValueError("搜狗翻译服务返回了无法识别的数据结构") from error
    return _split_translations(translated, len(descriptions))


def translate_batch(
    descriptions: list[str], *, engine: str, timeout: float = 30.0
) -> list[str]:
    if engine == "google":
        return translate_google_batch(descriptions, timeout=timeout)
    if engine == "sogou":
        return translate_sogou_batch(descriptions, timeout=timeout)
    raise ValueError(f"不支持的翻译引擎：{engine}")


def translate_with_retry(
    descriptions: list[str], *, engine: str, retries: int, timeout: float
) -> list[str]:
    """Translate with exponential backoff; split a rejected batch when possible."""
    last_error: Exception | None = None
    for attempt in range(retries + 1):
        try:
            return translate_batch(descriptions, engine=engine, timeout=timeout)
        except HTTPError as error:
            last_error = error
            if error.code == 429:
                if attempt == retries:
                    raise RuntimeError("翻译服务持续限流，请稍后重新运行脚本续传") from error
                retry_after = error.headers.get("Retry-After")
                wait_seconds = float(retry_after) if retry_after else min(30 * 2**attempt, 300)
                print(f"翻译服务限流，{wait_seconds:g} 秒后重试")
                time.sleep(wait_seconds)
                continue
            if attempt == retries:
                break
            time.sleep(min(2**attempt, 8))
        except (URLError, TimeoutError, json.JSONDecodeError, ValueError) as error:
            last_error = error
            if attempt == retries:
                break
            time.sleep(min(2**attempt, 8))

    if len(descriptions) == 1:
        raise RuntimeError(f"词条翻译失败：{descriptions[0]}") from last_error

    midpoint = len(descriptions) // 2
    return translate_with_retry(
        descriptions[:midpoint], engine=engine, retries=retries, timeout=timeout
    ) + translate_with_retry(
        descriptions[midpoint:], engine=engine, retries=retries, timeout=timeout
    )


def pending_descriptions(connection: sqlite3.Connection, *, overwrite: bool) -> list[str]:
    where_clause = "" if overwrite else "WHERE COALESCE(TRIM(description_zh), '') = ''"
    rows = connection.execute(
        f"""
        SELECT DISTINCT TRIM(description_en)
        FROM gene_annotation
        {where_clause}
        ORDER BY TRIM(description_en)
        """
    ).fetchall()
    return [row[0] for row in rows if row[0]]


def fill_translations(
    database: Path,
    *,
    engine: str,
    batch_size: int,
    delay: float,
    retries: int,
    timeout: float,
    overwrite: bool,
    limit: int | None,
) -> tuple[int, int]:
    connection = sqlite3.connect(database)
    try:
        descriptions = pending_descriptions(connection, overwrite=overwrite)
        if limit is not None:
            descriptions = descriptions[:limit]
        total = len(descriptions)
        updated_rows = 0

        for batch_number, batch in enumerate(_chunks(descriptions, batch_size), start=1):
            translations = translate_with_retry(
                batch, engine=engine, retries=retries, timeout=timeout
            )
            for english, chinese in zip(batch, translations, strict=True):
                cursor = connection.execute(
                    """
                    UPDATE gene_annotation
                    SET description_zh = ?
                    WHERE TRIM(description_en) = ?
                      AND (? OR COALESCE(TRIM(description_zh), '') = '')
                    """,
                    (chinese, english, overwrite),
                )
                updated_rows += cursor.rowcount
            connection.commit()

            completed = min(batch_number * batch_size, total)
            print(f"已翻译 {completed}/{total} 个词条，更新 {updated_rows} 条基因记录")
            if completed < total and delay:
                time.sleep(delay)
        return total, updated_rows
    finally:
        connection.close()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="补全基因功能注释的中文翻译")
    parser.add_argument("--database", type=Path, default=DEFAULT_DATABASE)
    parser.add_argument("--engine", choices=("google", "sogou"), default="google")
    parser.add_argument("--batch-size", type=int, default=40)
    parser.add_argument("--delay", type=float, default=0.1)
    parser.add_argument("--retries", type=int, default=3)
    parser.add_argument("--timeout", type=float, default=30.0)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.batch_size < 1:
        raise SystemExit("--batch-size 必须大于 0")
    if args.limit is not None and args.limit < 1:
        raise SystemExit("--limit 必须大于 0")
    if not args.database.is_file():
        raise SystemExit(f"数据库不存在：{args.database}")

    translated, updated = fill_translations(
        args.database,
        engine=args.engine,
        batch_size=args.batch_size,
        delay=max(args.delay, 0),
        retries=max(args.retries, 0),
        timeout=args.timeout,
        overwrite=args.overwrite,
        limit=args.limit,
    )
    print(f"完成：翻译 {translated} 个唯一词条，更新 {updated} 条基因记录")


if __name__ == "__main__":
    main()
