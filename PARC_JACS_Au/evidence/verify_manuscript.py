"""Verify protected artwork, data hashes, compiled references, and SI coverage."""
from pathlib import Path
import hashlib, json, re, subprocess
import pymupdf

PAPER=Path(__file__).resolve().parents[1]
BASE='ad9859ed1d537f64308e2b2a9dff50cfba02f38c'
report={'base_commit':BASE,'main_artwork':{},'pdfs':{}}
for name in ['Fig1','Fig2','Fig3','Fig4','TOC']:
    rel=f'PARC_JACS_Au/figures/{name}.pdf'
    original=subprocess.check_output(['git','show',f'{BASE}:{rel}'],cwd=PAPER.parent)
    current=(PAPER/'figures'/f'{name}.pdf').read_bytes()
    assert current==original,name
    report['main_artwork'][name]=hashlib.sha256(current).hexdigest()
original=subprocess.check_output(['git','show',f'{BASE}:PARC_JACS_Au/main.tex'],cwd=PAPER.parent).decode()
current=(PAPER/'main.tex').read_text()
for pattern in [r'\\documentclass[^\n]+',r'\\title\{[^\n]+',r'\\author\{[^\n]+',r'\\affiliation[^\n]+',r'\\alsoaffiliation[^\n]+']:
    assert re.findall(pattern,original)==re.findall(pattern,current),pattern
report['title_authors_affiliations_template_preserved']=True
for name in ['main','si']:
    log=(PAPER/'build'/f'{name}.log').read_text()
    assert not re.search(r'undefined references|Reference .+ undefined|Citation .+ undefined|Overfull \\[hv]box',log),name
    with pymupdf.open(PAPER/'build'/f'{name}.pdf') as doc:
        text='\n'.join(p.get_text() for p in doc)
        assert '??' not in text,name
        report['pdfs'][name]={'pages':len(doc),'sha256':hashlib.sha256((PAPER/'build'/f'{name}.pdf').read_bytes()).hexdigest()}
        if name=='si':
            assert all(f'Figure S{i}:' in text for i in range(1,8))
report['si_figures']=7
report['numeric_check']=json.loads((PAPER/'evidence/independent_checks.json').read_text())
report['config_check']=json.loads((PAPER/'evidence/recovered_training_checks.json').read_text())
(PAPER/'evidence/manuscript_verification.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'protected_main_figures':5,'SI_figures':7,'PDF_pages':{k:v['pages'] for k,v in report['pdfs'].items()},'verified':True}))
