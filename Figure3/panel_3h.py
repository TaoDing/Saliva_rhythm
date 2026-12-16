"""Panel 3h: export available original gel images without pixel modifications.
The final manuscript crop and montage cannot be reconstructed from saved instructions.
"""
from pathlib import Path
import shutil
root=Path('Hst5_degradation')
out=Path('panel_assets');out.mkdir(exist_ok=True)
for name in ['pg','pm','Fn','Ra','pa']:
    shutil.copy2(root/(name+'.tif'), out/('panel_3h_'+name+'.tif'))
