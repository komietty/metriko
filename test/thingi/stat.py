# stat.py <impossible> <e2e result>...: the stat.py of 2026-10-31, ok over the models whose field admits a quad mesh
import sys,re,collections
imp=set(l.strip() for l in open(sys.argv[1]))
def cat(l):
    if ' rc=0 ' in l: return 'ok'
    if 'rc=142' in l: return 'timeout'
    m=re.search(r'threw: (.{0,40})',l)
    if m: return re.sub(r'\d+(\.\d+)?','N',m.group(1)).strip()
    return 'rc='+re.search(r'rc=(\d+)',l).group(1)
for f in sys.argv[2:]:
    R={l.split()[0]:l for l in open(f)}
    pos=[k for k in R if k not in imp]
    ok=sum(cat(R[k])=='ok' for k in pos); oki=sum(cat(R[k])=='ok' for k in R if k in imp)
    print(f, 'n',len(R),'ok_all',ok+oki,'possible',len(pos),'ok_possible',ok, f'{ok/len(pos)*100:.1f}%', 'ok_in_impossible',oki)
    print(collections.Counter(cat(R[k]) for k in pos if cat(R[k])!='ok').most_common())
