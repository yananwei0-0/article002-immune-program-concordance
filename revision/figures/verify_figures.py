"""Check the regenerated figure files against the frozen reference manifest."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
from PIL import Image
import fitz
P=Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--portable', action='store_true',
    help='Check exact decoded RGBA against the documented reference renders instead of raster file bytes.')
args = parser.parse_args()
data=json.loads((P/'Reproduction_Manifest.json').read_text())
rasters=json.loads((P/'Raster_references.json').read_text())
def sha(b): return hashlib.sha256(b).hexdigest()
def check_raster(path):
    expected=rasters[path.name]
    with Image.open(path) as im:
        if list(im.size)!=expected['size']:
            return False
        code=sha(im.convert('RGBA').tobytes())
    if code==expected['reference_rgba']:
        return True
    if code==expected.get('macos_rgba'):
        print(path.name, 'matches documented macOS raster variant')
        return True
    return False
failures=[]
for name, expected in data['source_sha256'].items():
    path=P/name
    if not path.is_file() or sha(path.read_bytes())!=expected:
        failures.append('Source mismatch: '+name)
for name, ref in data['figures'].items():
    f=P/'Figures'/name
    try:
        with Image.open(f.with_suffix('.tiff')) as im:
            checks={'TIFF bytes':sha(f.with_suffix('.tiff').read_bytes())==ref['tiff_sha256'],
                    'TIFF dimensions':list(im.size)==ref['tiff_size'],
                    'TIFF dpi':list(im.info['dpi'])==[600.,600.]}
        checks['PNG bytes']=sha(f.with_suffix('.png').read_bytes())==ref['png_sha256']
        if args.portable:
            for ext in ['TIFF','PNG']:
                del checks[ext+' bytes']
                checks[ext+' pixels']=check_raster(f.with_suffix('.'+ext.lower()))
        with fitz.open(f.with_suffix('.pdf')) as doc:
            if len(doc)!=1:
                raise ValueError("Expected one PDF page")
            page=doc[0]
            pix=page.get_pixmap(matrix=fitz.Matrix(2,2))
            checks['PDF rendering']=sha(pix.samples)==ref['pdf_render_144dpi_sha256'] and [pix.width,pix.height]==ref['pdf_render_144dpi_size']
            checks['PDF vector-only']=len(page.get_images())==0
            checks['PDF text']=sha(page.get_text().encode())==ref['pdf_text_sha256']
        print(name, 'PASS' if all(checks.values()) else checks)
        failures.extend(name+': '+key for key,ok in checks.items() if not ok)
    except Exception as e:
        failures.append(name+': '+str(e))
if failures:
    print('Exact-match check failed (different software/font platforms can change rendering):')
    print('\n'.join(failures))
    sys.exit(1)
print('PASS: source hashes and 11 figures,', 'portable exact pixels' if args.portable else 'strict raster bytes')
