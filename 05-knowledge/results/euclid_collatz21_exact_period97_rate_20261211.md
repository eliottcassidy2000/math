# Exact 97-step drift in the depth-21 finite inverse Collatz game

11 December 2026. **The 21-visible finite inverse Bellman game has exact additive period 97 and increment 196.** This is not a result about convergence of ordinary positive-integer Collatz.

The complete 774,840,978-lane vectors at h=3286 and h=3383 satisfy
```
V_3383 = V_3286 + 196 * 1.
```
The independent stream comparison checked every physical lane of the two immutable frames. Its entire histogram is `196:774840978`. (The equal aggregate histograms against h512 suggested the comparison, but do not imply it.)

From positive horizons onward the Bellman iteration is a single time-homogeneous operator and commutes with adding a constant to every lane. Therefore for every h>=3286,
```
V_(h+97) = V_h + 196 * 1.
```
The exact asymptotic growth rate is **196/97**, and 97 is the least possible additive period, since any additive period d has integral increment d*196/97 and gcd(196,97)=1. The vector-onset horizon 3286 is a verified sufficient onset, not a claim of minimal onset.

The recorded raw maximum sequence is even simpler:
```
A_h = floor((196*h + 455)/97)  for every h >= 355.
```
Its prefix from 355 through 3383 was compared exactly, and the formula extends beyond the last frame by vector translation. The exceptional preceding horizon is h=354: the raw maximum is 720, one greater than the proposed formula. Thus 355 is the least eventual floor-formula onset. This scalar onset does not imply full-vector periodicity already at 355.

## Full replay

The frozen compressed hashes, headers and sizes:
- h3286: SHA-256 `e17e88f3e567e6a25b6af935eadc0cc7cc427561793a3782a51e9f1480d58b97`, (922624,20,3286,6623,6641,6644,367), 263,729,959 bytes.
- h3383: SHA-256 `218c53efe6a12fe1cdc56172b5c4ae32cc05128a1943a1bc88bcad264fb541a4`, (922624,20,3383,6819,6837,6840,367), 263,730,229 bytes.
- The [codec](euclid_p21_depth21_delta.py) reconstructs h3383 from h3286 with a 47,605-byte delta, SHA-256 `b0d17b58c563f658549ad4c4ff7c28d0844f86d7058dcfdfacbbd459763c4ddd`; the recovered compressed frame matches byte-for-byte. Full raw SHA-256 `fd5e8dd63c1534adf10e4a5e40bce5f2bec735567469917fbac8bf0c36429777`.

After checking those hashes, run this physical-lane/prefix verifier with the two frames as arguments. The unused fourth byte in each group is deliberately not a physical lane.
```python
import struct, subprocess, sys
import numpy as np
pa, pb = (subprocess.Popen(["zstd","-q","-dc","--",f],stdout=subprocess.PIPE)
          for f in sys.argv[1:3])
a,b = pa.stdout,pb.stdout
ha,hb = (struct.unpack("<7I",s.read(28)) for s in (a,b))
assert ha==(922624,20,3286,6623,6641,6644,367)
assert hb==(922624,20,3383,6819,6837,6840,367)
assert hb[3]-ha[3]==196
left,total=258_280_326,0
while left:
    n=min(left,1<<20)
    p=np.frombuffer(a.read(4*n),dtype=np.uint8).reshape(n,4)
    q=np.frombuffer(b.read(4*n),dtype=np.uint8).reshape(n,4)
    assert np.array_equal(p[:,:3],q[:,:3])
    left-=n
    total+=3*n
assert total==774_840_978
ra,rb=(np.frombuffer(s.read(4*(h[2]+1)),dtype="<i4")
       for s,h in ((a,ha),(b,hb)))
assert len(ra)==ha[2]+1 and len(rb)==hb[2]+1
assert np.array_equal(ra,rb[:len(ra)])
assert len(a.read())==len(b.read())==16*367
assert pa.wait()==pb.wait()==0
h=np.arange(355,hb[2]+1)
assert np.array_equal(rb[355:],(196*h+455)//97)
assert rb[354]==720 and (196*354+455)//97==719
```

The test came from a Farey near-denominator probe: (3383−512)=2871 and 5801*146−295*2871=1. That comparison had exactly the same multiplicity profile as h3286 versus h512, shifted by 196. Directly comparing the two complete vectors, rather than inferring equality from the multiplicities, closed the finite rate problem.
