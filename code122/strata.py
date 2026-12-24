"""Complete second-polygon counts using the two complementary branches."""
from fractions import Fraction as Q
import math,re
from pathlib import Path
from collections import Counter
def read(name):return Path(__file__).with_name(name).read_text().splitlines()
assert read('rank_cpu.txt')==read('rank_gpu.txt')
rows=[tuple(map(int,r.split())) for r in read('rank_cpu.txt')]
offset={int(p):(int(k),int(v)) for p,k,v in re.findall(r'p=(\d+) permutations=(\d+) orbits=\d+ T_nonzero=(\d+)', '\n'.join(read('newton2_offset.txt')))}
for p in (5,7,11,13):
 n=(p-3)//2
 hist=Counter(); total=0; count=0; all_singular=0
 for prime,code,weight in rows:
  if p!=prime:continue
  count+=1
  c=[code//(n+1)**j%(n+1) for j in range(n)]
  assert len(set(c)-{0})==sum(bool(x) for x in c)
  d=[r-sum(0<x<=r for x in c[:r]) for r in range(1,n+1)]
  hist[next((i for i,t in enumerate(d) if t),n)]+=weight
  if all(d):all_singular+=weight
  if p==5 or d[0] or max(d)>1:continue
  J={i for i in range(1,n) if not d[i]}
  b=sum(i+1 in J for i in J)
  f=sum(x==j+1 for j,x in enumerate(c))
  phases=p**(p-2)*Q(p-1,p)**(n-f+len(J)-b)*Q(p*p-p+1,p*p)**b
  assert phases.denominator==1
  total+=int(phases)*p*(p-1)*weight
 assert sum(hist.values())==math.factorial(p-2)
 assert [p,sum(hist.values())]+[hist[i] for i in range(n+1)]==next(list(map(int,row.split())) for row in read("cpu.txt") if int(row.split()[0])==p)
 print('prime',p,'profiles',count,'permutations',sum(hist.values()))
 if p==5: continue
 num,other=offset[p]
 assert all_singular==num
 print('P2 T=0',total,'T!=0',other,'combined',total+other)
 if p==7:assert total+other==63530460
