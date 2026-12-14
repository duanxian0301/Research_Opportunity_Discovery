from pathlib import Path
from PIL import Image
for f in sorted(Path('work').glob('*_600.png')):
 dest=Path('02_SUPPLEMENTARY_FIGURES' if f.name.startswith('Supplementary') else '01_MAIN_FIGURES')/(f.stem[:-4]+'.tiff')
 with Image.open(f) as im:
  im.convert('RGB').save(dest,compression='tiff_lzw',dpi=(600,600))
 with Image.open(dest) as im:im.load()
 print(dest.name,dest.stat().st_size)
