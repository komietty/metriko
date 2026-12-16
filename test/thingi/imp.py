# imp.py <singhist output> <out>: the rule of 2026-10-31, a cone of index >= 4, or a torus with one +1 and one -1 cone
import sys
imp=set()
for l in open(sys.argv[1]):
    p=l.split(); k=p[0][:-4]; chi=int(p[1][4:]); h={int(a):int(b) for a,b in (x.split(':') for x in p[2:])}
    if any(i>=4 for i in h): imp.add(k)
    elif chi==0 and h=={1:1,-1:1}: imp.add(k)
print(len(imp))
open(sys.argv[2],'w').write('\n'.join(sorted(imp))+'\n')
