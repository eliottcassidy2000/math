# Three independent clocks on the actual length-32 square joins

Use the [sharp common-horizon witness](https://github.com/eliottcassidy2000/math/blob/4ee62c1ac56f73b1ff4c74266f528e4b2e1f51bc/research/collatz-simultaneous-early-raw-square-join-sharp-32.md) at k=7, with base Pell exponent e=1396758314638357 and marked-state increment Q=15472074946510848. A marked-state return need not be a return of the unit itself. In the exponent family e+jQ the seed address B passes the following exact clocks:

* mod 19: (2,3,9), period 3;
* mod 41: (3,6,24,31,26,39,33), period 7;
* mod 641: 107 distinct entries, period 107.

All three periods are coprime. Thus all 2,247 CRT addresses from the product of these sets occur infinitely often, with the two actual square joins and both smaller rivals. This is independent steering of three clock phases *within a single Pell orbit of one witness*. It does not say every B mod 19 can be steered. In fact no seed using these very tapes can have B=0 mod 19 on any rung: the first raw sum there is 10 mod 19, a nonsquare. The affine expression is independent of the dyadic rung, and its slope denominator is prime to 19. No claim is made that the listed phase sets exhaust other Pell families.

For each clock p, work modulo 3ap, where a is the first raw-sum slope on the seed progression. This gives X/3 modulo ap, so division of (x²−c) by a determines the residue of the integer seed parameter modulo p. The state is periodic once its initial marked pair recurs, since every increment multiplies by the same norm-one unit. This is the same distinction between a named mark and the full transition that occurs in the [balanced-packet steering result](https://github.com/eliottcassidy2000/math/blob/db104e3f7835cbbfb4170ae903f0dcb48b80a77a/research/collatz-balanced-packet-steering-and-growing-mark-dimension.md), but these periods act on a fixed Pell family rather than on a bank of Collatz delay choices.

Append to the linked sharp-horizon Python replay:
```python
Q=15472074946510848
for p,t in [(19,3),(41,7),(641,107)]:
 M=3*a*p
 def state(j):return mul((6,1),unit(e+j*Q,M),M)
 vs=[]
 for j in range(t):
  X,Y=state(j)
  assert X%3==0 and (X//3)**2%a==c
  vs.append((B0+R*(((X//3)**2-c)//a))%p)
 print(p,vs[:10],len(set(vs)),state(t)==state(0))
 assert state(t)==state(0)
assert (c-a*B0*pow(R,-1,19))%19==10 and pow(10,9,19)==18
```
