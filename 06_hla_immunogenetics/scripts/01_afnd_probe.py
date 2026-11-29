"""Small, read-only AFND API pilot. Does not infer or validate the response schema."""
import argparse
import datetime
import hashlib
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

BASE = 'https://www.allelefrequencies.net/api/hla/allele-frequencies/search'
ROOT = Path(__file__).resolve().parents[1]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--country', default='Brazil')
    parser.add_argument('--allele', default='A*01:01')
    args = parser.parse_args()
    url = BASE + '?' + urlencode({'allele': args.allele, 'country': args.country, 'populationStandard': 'goldOnly'})
    request = Request(url, headers={'Accept': 'application/json', 'User-Agent': 'HLA-research-portfolio/0.1'})
    try:
        with urlopen(request, timeout=60) as response:
            raw = response.read()
            payload = json.loads(raw)
            content_type = response.headers.get('Content-Type')
    except (OSError, ValueError) as exc:
        raise SystemExit(f'API probe failed: {exc}. Check the official API documentation and retry manually.')
    out = ROOT / 'data' / 'raw'
    out.mkdir(parents=True, exist_ok=True)
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    path = out / f'afnd_probe_{stamp}.json'
    path.write_bytes(raw)
    meta = {'url': url, 'retrieved_utc': stamp, 'sha256': hashlib.sha256(raw).hexdigest(), 'content_type': content_type, 'bytes': len(raw), 'payload_type': type(payload).__name__, 'top_level_keys': list(payload) if isinstance(payload, dict) else None}
    path.with_suffix('.manifest.json').write_text(json.dumps(meta, indent=2), encoding='utf-8')
    print(json.dumps(meta, indent=2))
    print('Response preview:', json.dumps(payload, ensure_ascii=False)[:1500])
    print('Saved:', path)
    print('Inspect schema, pagination and completeness before bulk acquisition.')

if __name__ == '__main__':
    main()
