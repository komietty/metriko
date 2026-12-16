# mklist.py <main result> <out list>: the 1008 rule of 2026-10-30, ccw failures of main plus every 5th main success.
# the original took every 5th rc=0 line in the completion order of its xargs run, which is lost: here the successes
# are in numeric id order instead
import sys
R={l.split()[0]:l for l in open(sys.argv[1])}
ccw={k for k,l in R.items() if 'ccw' in l}
ok=sorted((k for k,l in R.items() if ' rc=0 ' in l), key=int)
mainok=set(ok[4::5][:300])
print('n',len(R),'ok',len(ok),'ccw',len(ccw),'mainok',len(mainok),'overlap',len(ccw&mainok))
ids=sorted(ccw|mainok, key=int)
open(sys.argv[2],'w').write('\n'.join(ids)+'\n'); print('list',len(ids))
