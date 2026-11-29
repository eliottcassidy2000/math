from itertools import product
from math import isqrt

def v2(n):
 return (n&-n).bit_length()-1

def ride(x, signs):
 a=0
 for e in signs:
  y=3*x+e
  s=v2(y)
  x=y>>s
  a+=s
 return x,a

def prime(n):
 return n>=2 and all(n%d for d in range(2,isqrt(n)+1))

def main():
 for r,length,bound,words in [(5,1,4,1),(7,2,6,2),(19,3,9,4)]:
  good=[w for w in product([-1,1],repeat=length) if ride(r,w)==(1,bound)]
  assert len(good)==words
  for k in range(bound+1,bound+10):
   center=r<<k
   dest=(r*3**length)<<(k-bound)
   assert all(ride(center+r,w)==(dest+1,bound) and
              ride(center-r,[-e for e in w])==(dest-1,bound) for w in good)
   for p in [2**k+1]:
    d=2**bound-r*3**length
    assert d in [-1,1] and 2**bound*(dest+1)-r*3**length*p==d
 # Unique signed residue paths for the 7 radius.
 assert ride(7,(1,1,1,1,1))==(1,11)
 assert ride(7,(-1,-1))==(7,3)
 for k in range(7,30):
  u=63*(1<<(k-6))
  assert ride(7*((1<<k)+1),(-1,1))==(u+1,6)
  assert ride(7*((1<<k)+1),(1,-1))==(u+1,6)
  assert ride(7*((1<<k)+1),(1,)*5)==(1701*(1<<(k-11))+1,11) if k>=12 else True
  assert u%7==0
 assert prime(251) and 253==11*23 and prime(64513) and 64511==31*2081
 for idx in range(3,12):
  k=1<<idx
  q=63*(1<<(k-6))+1
  assert (q%11==0)==(idx%4==3)
  assert (q%23==0)==(idx%10==3)
  assert ((1<<k)+1)%7 in (3,5)
 for m in range(1,20):
  # The two arithmetic precursors of the inherited physical rail.
  k=m+2
  assert ride((1<<k)-1,(1,))[0]==6*(1<<m)-1
  assert ride((1<<k)+1,(-1,))[0]==6*(1<<m)+1
 print('balanced Collatz lifts, 5/7/19 word counts and prime examples verified')

if __name__=='__main__':
 main()
