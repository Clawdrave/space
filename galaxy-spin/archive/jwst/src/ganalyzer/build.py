"""Compile the archived Ganalyzer source, unedited. Input: ganalyzer.cpp from web.archive.org/web/20190715180221id_/http://vfacstaff.ltu.edu/lshamir/downloads/ganalyzer/ganalyzer.cpp (kept in the bulk folder, not copied here)."""
import sys, os, hashlib, subprocess, glob
src,out=sys.argv[1:3]; raw=open(src,'rb').read(); assert hashlib.sha256(raw).hexdigest()=='306884d878d3efb462f5ac1600f198bcf0a97f868d2cef26e3fbb62514ecaec2'
L=raw.decode('latin1').replace('\r\n','\n').split('\n'); a=next(i for i,l in enumerate(L) if l.startswith('#define SPIRAL')); b=next(i for i,l in enumerate(L) if l.startswith('long ClassifyGalaxy')); os.makedirs(out,exist_ok=True); open(os.path.join(out,'ganalyzer_orig.inc'),'w').write('\n'.join(L[a:b]))
here=os.path.dirname(os.path.abspath(__file__)); vc=sorted(glob.glob(r'C:\Program Files (x86)\Microsoft Visual Studio\2022\*\VC\Auxiliary\Build\vcvars64.bat'))[0]
bat=os.path.join(out,'b.bat'); open(bat,'w').write(f'@echo off\ncall "{vc}" >nul\ncd /d "{out}"\ncl /nologo /O2 /fp:precise /EHsc /std:c++17 /Zc:strictStrings- /D_CRT_SECURE_NO_WARNINGS /w /LD /I "{here}" /I "{out}" "{os.path.join(here,"driver.cpp")}" /Fe:gan.dll\n')
r=subprocess.run(['cmd','/c',bat],capture_output=True,text=True); print(r.stdout[-3000:],r.stderr[-1500:]); print('built',os.path.exists(os.path.join(out,'gan.dll')),'| original lines',a+1,'to',b)
