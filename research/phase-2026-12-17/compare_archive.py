"""Compare regenerated raw certificates to the reference uncompressed byte streams."""
from pathlib import Path
from hashlib import sha256
import argparse
import json

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    args = parser.parse_args()
    info = json.loads(Path(__file__).with_name('archive.json').read_text(encoding='utf8'))
    for name,row in info.items():
        for suffix,prefix in [('bin','base'),('refined','refined')]:
            path = args.folder / f'{name}.{suffix}'
            fingerprint = sha256()
            with path.open('rb') as stream:
                for block in iter(lambda:stream.read(1<<20),b''):
                    fingerprint.update(block)
            if path.stat().st_size != row[prefix+'_bytes'] or fingerprint.hexdigest()!=row[prefix+'_sha256']:
                raise ValueError(f'Unexpected bytes in {path.name}')
            print('matched',path.name,flush=True)
