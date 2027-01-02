"""Build copies of the original with one handed step changed at a time, to see which step makes it treat mirror images differently."""
import sys, os, glob, subprocess
out=sys.argv[1]; here=os.path.dirname(os.path.abspath(__file__)); s=open(os.path.join(out,'ganalyzer_orig.inc')).read()
def rep(t,a,b): assert t.count(a)==1,(t.count(a),a); return t.replace(a,b)
A='             if (b-c>=0)\n'; gap=lambda t: rep(t,A,'             if (b-c>=0 && peak_groups[peak_group_count][b-c]!=-1)\n')                       # the "no peak" code -1 is read as an angle of -1 degree
pos=lambda t: rep(t,'int x=center_x+sin(rot*M_PI/180)*dist2;','int x=(int)floor(center_x+sin(rot*M_PI/180)*dist2+0.5);').replace('int y=center_y-cos(rot*M_PI/180)*dist2;','int y=(int)floor(center_y-cos(rot*M_PI/180)*dist2+0.5);')   # cut to whole pixels -> round
cen=lambda t: rep(rep(t,'for (int b=y-2;b<y+2;b++)','for (int b=y-2;b<=y+2;b++)'),'for (int a=x-2;a<x+2;a++)','for (int a=x-2;a<=x+2;a++)')     # centre search uses a 4-pixel lopsided box
import re
def med(t):    # mean over a small box -> median over 5x5 pixels (text of the 2025 paper)
    a=t.index('         for (int b=(int)min(-1,radius/-30.0)'); b=t.index('         values[rad_count][rot]=sum;'); return t[:a]+'         { double q[25]; int n=0; for (int b=-2;b<=2;b++) for (int a=-2;a<=2;a++) if (x+a>=0 && x+a<matrix->width && y+b>=0 && y+b<matrix->height) { double v=matrix->pixel(x+a,y+b,0).intensity; int j=n++; while (j>0 && q[j-1]>v) { q[j]=q[j-1]; j--; } q[j]=v; } sum=n?((n&1)?q[n/2]:(q[n/2-1]+q[n/2])/2):0; }\n'+t[b:]
v25=lambda t: rep(rep(med(t),'MeanFilter(values[rad_count], 360,30,1);','MeanFilter(values[rad_count], 360,5,1);'),'if (group_size<0.5*rad_count) continue;','if (group_size<5) continue;')      # light smoothing = the line left commented out in the source; short arm pieces kept, as in the paper's Figure 3
V=dict(gap=gap,pos=pos,cen=cen,all=lambda t: cen(pos(gap(t))),v2025=v25,v2025gap=lambda t: gap(v25(t)),v2025all=lambda t: cen(pos(gap(v25(t))))); vc=sorted(glob.glob(r'C:\Program Files (x86)\Microsoft Visual Studio\2022\*\VC\Auxiliary\Build\vcvars64.bat'))[0]; L=['@echo off',f'call "{vc}" >nul 2>nul']
for k,f in V.items():
    d=os.path.join(out,k); os.makedirs(d,exist_ok=True); open(os.path.join(d,'ganalyzer_orig.inc'),'w').write(f(s)); L.append(f'cd /d "{d}" & cl /nologo /O2 /fp:precise /EHsc /std:c++17 /Zc:strictStrings- /D_CRT_SECURE_NO_WARNINGS /w /LD /I "{d}" /I "{here}" "{os.path.join(here,"driver.cpp")}" /Fe:gan.dll')
b=os.path.join(out,'v.bat'); open(b,'w').write('\n'.join(L)); print(subprocess.run(['cmd','/c',b],capture_output=True,text=True).stdout[-600:]); print({k:os.path.exists(os.path.join(out,k,'gan.dll')) for k in V})
