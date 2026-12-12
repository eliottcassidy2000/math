# Erdős #422: both step-16 chart orbits fail modulo 5

The [previous step-14 exclusion](./littlewood_erdos422_affine_period_14_and_first_modular_lift_20261212.md) found that step 16 is the first even step passing the full binary lift test. Now the exact integer lift rules out **step 16 too**. There are 24 normalized binary-pass residue charts. They comprise just two families under time translation. Every one fails the exact offset system modulo 5. Therefore no eventual positive trajectory with Q(n+16)=Q(n)+8 satisfies the recurrence, even though the binary test alone has witnesses.

## Two orbit representatives and small certificates

With the notation and zero-based row numbering of the previous note, take representatives
```
[0,0,0,0,8,12,4,12,12,0,12,4,12,0,0,0]
[0,0,8,0,8,0,8,0,8,0,4,0,8,0,8,0]
```
For the first representative, 3 row 0 + 1 row 1 + 2 row 10 + 1 row 16 gives 0 = 2 mod 5. For the second, 4 row 2 + 4 row 3 + 2 row 9 + 4 row 10 + 1 row 11 + 3 row 12 + 1 row 18 gives 0 = 4 mod 5. The modular row coefficients are ordinary integers reduced mod 5. A time translation rotates the 32-entry extended chart formed by the sixteen v_r followed by v_r+8 mod 16. Keeping rotations whose first entry is the minimum gives precisely the 24 normalized charts in the replay.

The computational exhaustion was run by repeatedly asking for a Boolean model of the duplicate-edge chart constraints, then adding one clause excluding that chart's sixteen selected values. Both the general solver and the SAT-tactic solver returned UNSAT after 24 charts. The replay below instead checks the explicit 24 charts and adds their exclusions all at once. It reports the same residual satisfiability question in one call. The second replay checks the two short row combinations with no solver. This excludes that affine-tail type, not the existence or missing-value question for the original Q trajectory. Step 18's binary check timed out here and is not excluded. Step 20's binary gate passes, but its exact lift is not decided.

```python
import ctypes,sys
L=int(sys.argv[1]); h=L//2
lib=ctypes.CDLL('libz3.so.4')
lib.Z3_mk_config.restype=ctypes.c_void_p
lib.Z3_mk_context.argtypes=[ctypes.c_void_p];lib.Z3_mk_context.restype=ctypes.c_void_p
lib.Z3_eval_smtlib2_string.argtypes=[ctypes.c_void_p,ctypes.c_char_p];lib.Z3_eval_smtlib2_string.restype=ctypes.c_char_p
C=[]
def atom(b,n): return f"{b}_{n}"
def add(*a):C.append('(assert (or '+' '.join(a)+'))')
def not_(a):return f'(not {a})'
def choose(b):
 a=[atom(b,x) for x in range(L)]
 for x in a: C.append(f'(declare-const {x} Bool)')
 add(*a)
 for i in range(L):
  for j in range(i):add(not_(a[i]),not_(a[j]))
for n in range(L): choose(f'v{n}')
for w in range(h,L):add(not_(atom('v0',w)))
for n in range(1,L):
 for x in range(h):
  for w in range(L):
   if min(w,(w+h)%L)<x:add(not_(atom('v0',x)),not_(atom(f'v{n}',w)))
for n in range(L):
 C.append(f'(declare-const bit{n} Bool)')
 for n2 in [n,n+L]:
  for j in [1,2]:
   sel=(n2-j)%L; carry=(n2-j-sel)//2
   b=f't{n2}_{j}';choose(b)
   for x in range(L):
    parent=n2-carry-x
    dest=parent%L; shift=(parent-dest)//2
    for w in range(L):
     add(not_(atom(f'v{sel}',x)),not_(atom(f'v{dest}',w)),atom(b,(w+shift)%L))
  q0=(n2-n)//2
  for x in range(L):
   for y in range(L):
    f=[not_(atom(f't{n2}_1',x)),not_(atom(f't{n2}_2',y))]
    add(*f,f'bit{n}',atom(f'v{n}',(x+y-q0)%L))
    add(*f,f'(not bit{n})',atom(f'v{n}',(x+y+h-q0)%L))
C.append('(assert (not (xor '+' '.join(f'bit{n}' for n in range(L))+')))')
charts=[[0,0,0,0,8,12,4,12,12,0,12,4,12,0,0,0],[0,0,0,8,12,4,12,12,0,12,4,12,0,0,0,8],[0,0,0,8,8,8,8,0,4,12,4,4,8,4,12,4],[0,0,8,0,8,0,8,0,8,0,4,0,8,0,8,0],[0,0,8,12,4,12,12,0,12,4,12,0,0,0,8,8],[0,0,8,8,8,8,0,4,12,4,4,8,4,12,4,8],[0,12,4,12,0,0,0,8,8,8,8,0,4,12,4,4],[0,4,0,8,0,8,0,8,8,0,8,0,8,0,8,0],[0,4,12,4,4,8,4,12,4,8,8,8,0,0,0,0],[0,8,0,0,8,0,8,0,8,0,8,0,4,0,8,0],[0,8,0,4,0,8,0,8,0,8,8,0,8,0,8,0],[0,8,0,8,0,0,8,0,8,0,8,0,8,0,4,0],[0,8,0,8,0,4,0,8,0,8,0,8,8,0,8,0],[0,8,0,8,0,8,0,4,0,8,0,8,0,8,8,0],[0,8,0,8,0,8,0,8,0,4,0,8,0,8,0,8],[0,8,0,8,0,8,0,8,12,8,0,8,0,8,0,0],[0,8,0,8,0,8,12,8,0,8,0,8,0,0,8,0],[0,8,0,8,0,8,8,0,8,0,8,0,8,0,8,12],[0,8,0,8,12,8,0,8,0,8,0,0,8,0,8,0],[0,8,0,8,8,0,8,0,8,0,8,0,8,12,8,0],[0,8,12,4,12,12,0,12,4,12,0,0,0,8,8,8],[0,8,12,8,0,8,0,8,0,0,8,0,8,0,8,0],[0,8,8,0,8,0,8,0,8,0,8,12,8,0,8,0],[0,8,8,8,8,0,4,12,4,4,8,4,12,4,8,8]] if L==16 else []
def inconsistent(v,p):
 def q(n):r=n%L;return (n-r)//2+v[r]
 M=[]
 for n in range(2*L):
  a=(n-1)%L;b=(n-2)%L;i=n-q(n-1);j=n-q(n-2)
  row=[0]*(L+1)
  for k,c in [(i%L,2),(j%L,2),(n%L,-2),(a,-1),(b,-1)]:row[k]+=c
  e=q(n)-q(i)-q(j);assert e%h==0;row[-1]=e//h
  M.append([x%p for x in row])
 z=0
 for j in range(L):
  k=next((k for k in range(z,len(M)) if M[k][j]),None)
  if k is None:continue
  M[z],M[k]=M[k],M[z];c=pow(M[z][j],-1,p);M[z]=[x*c%p for x in M[z]]
  for k in range(z+1,len(M)):
   c=M[k][j]
   if c:M[k]=[(y-c*x)%p for x,y in zip(M[z],M[k])]
  z+=1
 return any(row[-1] for row in M[z:])

def check_chart(v):
 def q(n):r=n%L;return (n-r)//2+v[r]
 E=[q(n)-q(n-q(n-1))-q(n-q(n-2)) for n in range(2*L)]
 assert all(e%h==0 for e in E)
 b=[(e//h)%2 for e in E]
 assert b[:L]==b[L:] and sum(b[:L])%2==0
 assert inconsistent(v,5)
for v in charts:
 check_chart(v)
 add(*[not_(atom(f'v{i}',j)) for i,j in enumerate(v)])
header='(set-option :timeout '+sys.argv[2]+')\n(set-logic QF_BV)\n'
s=header+'\n'.join(C)+'\n(check-sat)\n(get-info :reason-unknown)\n'
ctx=lib.Z3_mk_context(lib.Z3_mk_config())
print(L,len(charts),len(C),flush=True)
print(lib.Z3_eval_smtlib2_string(ctx,s.encode()).decode(),flush=True)

```

```python
cases=[{"v":[0,0,0,0,8,12,4,12,12,0,12,4,12,0,0,0],"comb":[[0,3],[1,1],[10,2],[16,1]],"res":2},{"v":[0,0,8,0,8,0,8,0,8,0,4,0,8,0,8,0],"comb":[[2,4],[3,4],[9,2],[10,4],[11,1],[12,3],[18,1]],"res":4}]
for case in cases:
 v=case["v"]; L=len(v);h=L//2
 def q(n):return (n-n%L)//2+v[n%L]
 def row(n):
  i=n-q(n-1);j=n-q(n-2)
  a=[0]*(L+1)
  for r,c in [(i,2),(j,2),(n,-2),(n-1,-1),(n-2,-1)]:a[r%L]+=c
  a[L], rem=divmod(q(n)-q(i)-q(j),h)
  assert rem==0
  return a
 assert [sum(c*row(n)[j] for n,c in case["comb"])%5 for j in range(L+1)]==[0]*L+[case["res"]]

```
