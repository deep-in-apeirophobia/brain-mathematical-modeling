"""Optional provenance check. Pass a local path to retain a private inspection image."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import tempfile
import subprocess
import pymupdf

meta=json.loads(Path(__file__).with_name('figure1.json').read_text())
with tempfile.TemporaryDirectory() as d:
    path=Path(d)/'source.pdf'
    subprocess.run(['curl','-fsSL','--retry','4','--retry-delay','20','-o',path,meta['pdf']],check=True)
    assert sha256(path.read_bytes()).hexdigest()==meta['sha256']
    with pymupdf.open(path) as doc:
        ref,_,w,h,*_=doc[meta['page']-1].get_images()[0]
        assert (w,h)==(917,462)
        if len(sys.argv)>1:
            Path(sys.argv[1]).write_bytes(doc.extract_image(ref)['image'])
        print('PDF digest and Figure 1 dimensions verified. Compare the manual reads with the source.')
