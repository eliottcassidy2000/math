# Erdős #422: step 14 is impossible, but the first modular gate breaks at 16

[Hadamard's duplicate-edge lift test](https://github.com/eliottcassidy2000/math/commit/43062836b227247237ce4f8706fb71ea36f9ffae) excludes affine tails of step 2 through 12 (even steps), with gain half the step. A direct finite SAT encoding extends that exclusion to **step 14**. But the entire modular lift test, including the closing parity, is **satisfiable at step 16**. An explicit witness below is still impossible as an actual tail: four recurrence rows already contradict one another mod 5 after retaining the integer offsets. This is a boundary for the method, not a claim about whether the original sequence omits 7.

## SAT gate

For L=2h use one-hot variables for v_r in {0,...,L-1}, where Q(Lm+r)=hm+v_r+Lz_r. Shift the origin so v_0 is a minimum of the doubled chart Q(n) mod L for 0<=n<2L. This is legitimate because an eventual affine solution remains an eventual solution after a time translation; both parent addresses tend to infinity. The doubled chart consists of v_r and v_r+h mod L.

Put q(n)=(n-r)/2+v_r for r=n mod L. Each parent expression q(n-q(n-j)) mod L is implemented as a lookup. Selecting v_{n-j mod L} fixes its address and carry; selecting v at that address fixes the one-hot output. For n and n+L, require the same bit e_n satisfying
```
q(n) = q(n-q(n-1)) + q(n-q(n-2)) + h*e_n (mod L).
```
Require XOR_n e_n=0. This implements exactly the duplicate-edge agreement and the closing condition. A necessary condition for an actual tail is enough for the step-14 exclusion. The solver results are UNSAT at 12 and 14, SAT at 16 and 20. Since every even step through 14 is independently excluded, step 16 is the first at which this modular gate can allow a chart.

## Keeping the integer offsets

For any complete residue chart put I=n-q(n-1), J=n-q(n-2), a=(n-1) mod L, b=(n-2) mod L, and E_n=q(n)-q(I)-q(J). The exact equation is
```
2z_(I mod L) + 2z_(J mod L) - 2z_(n mod L) - z_a - z_b = E_n/h.
```
Indeed the true parent I-Lz_a retains residue I and subtracts exactly hz_a from its q value. The binary test is just reducing this system mod 2.

At step 16 use v=[0,0,8,8,8,8,0,4,12,4,4,8,4,12,4,8]. The two edge readings agree and the required bits are 1010001011100011, an even number of ones. But the row combination below annihilates every coefficient on the left mod 5 and has right-hand side 2 mod 5. Row numbers start at zero in the doubled chart:
```
2*row[0] + 3*row[6] + 1*row[7] + 1*row[22].
```
No exact affine tail can lift this chart. Other step-16 charts are not ruled out by this particular four-row certificate.

## Replays

The first Python snippet uses the system Z3 shared library to solve a Boolean encoding with ordinary SAT tactics. Save as q.py and run e.g. `python q.py 14 160000` (the second argument is a timeout in milliseconds). A timeout is not an exclusion. The second snippet verifies the step-16 modular pass and the four-row obstruction without a solver.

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
header='(set-option :timeout '+sys.argv[2]+')\n(set-logic QF_BV)\n'
s=header+'\n'.join(C)+'\n(check-sat)\n(get-info :reason-unknown)\n'
ctx=lib.Z3_mk_context(lib.Z3_mk_config())
print(L,len(C),flush=True)
print(L,lib.Z3_eval_smtlib2_string(ctx,s.encode()).decode(),flush=True)

```

```python
v=[0,0,8,8,8,8,0,4,12,4,4,8,4,12,4,8]
L=len(v); h=L//2
def q(n): return (n-n%L)//2+v[n%L]
E=[q(n)-q(n-q(n-1))-q(n-q(n-2)) for n in range(2*L)]
assert all(e%h==0 for e in E)
F=[(e//h)%2 for e in E]
assert F[:L]==F[L:] and sum(F[:L])%2==0
def row(n):
 i=n-q(n-1);j=n-q(n-2); a=(n-1)%L;b=(n-2)%L
 V=[0]*(L+1)
 for k,c in [(i,2),(j,2),(n,-2),(a,-1),(b,-1)]:
  V[k%L]+=c
 V[-1]=E[n]//h
 return V
comb=[[0,2],[6,3],[7,1],[22,1]]
assert [sum(c*row(n)[j] for n,c in comb)%5 for j in range(L+1)]==[0]*L+[2]

```
