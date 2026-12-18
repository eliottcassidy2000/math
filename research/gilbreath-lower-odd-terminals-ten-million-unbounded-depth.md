# All lowered Gilbreath terminals through ten million, and an unbounded-depth obstruction

**Finite exact:** For every consecutive odd-prime pair q<p<=10,000,000,
replace the last prime p in the leading prefix by any odd integer
q<x<=p, imposing no congruence or comparison marks. The apex is 1 in
all **4,335,417 strict replacements** and **664,577 true endpoints**.
The last prime checked is 9,999,991. Every such interval is permanently
binary by depth **135** (the depth-one entry is the first gap).
The worst endpoint for permanent binarity is 7,623,457, preceded by
7,623,439. The separate width-one milestone is at depth 126.

**Unconditional obstruction:** Neither early binarity nor early
coalescence at any fixed residue precision can have a uniform depth
bound on the actual leading prime diagonal. This is not an obstruction
to the final apex being 1.

## Exact interval and bounded register for the finite result

Freeze the old right diagonal for the prime prefix through q.
The moving first half-gap ranges over every integer in
`[1,(p-q)/2]`. Every later move before the final mixed comparison is
`z -> |z-a|` with integer fixed driver a (half the corresponding
old diagonal value). An integer interval folds to an integer interval
exactly: reflect an interval on one side of a, or keep lower endpoint
zero and take the larger distance to an endpoint if it straddles a.
Thus there is no need for any residue or comparison marks. This extends
[the smaller-terminal ledger calculation](https://github.com/eliottcassidy2000/math/blob/d8d961c07f90806ce4e1dd4dbacf46385c95dcd9/research/weil-gilbreath-lower-terminal-alias-mod4-and-exact-ledger-interval.md)
to both odd residue classes and a larger input range, but not to
replacements above p.

For a cutoff K, retain only the true diagonal through depth K.
Inductively all deeper old even cells have height 0 or 2, and the old
apex is 1. If the new interval reaches depth K inside [0,1] in half-gap
units, every unread even driver is 0 or 1, preserving [0,1]. At the
last comparison the old apex 1 then gives |2z−1|=1. For short prefixes
test the final even cell directly. The base prefix (2,3) has apex 1.
The same induction certifies the actual diagonal and every allowed
replacement; it does not assume the Gilbreath wall at later primes.
The 256-cell run independently tests the sharper 135-cell bound:
there is no high value after depth 135 in the checked cells or the
inductively certified tail. Unlike the [curried Pascal boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md),
this keeps the actual integer interval until it reaches the binary regime.

## Why no fixed depth can work indefinitely

For each R>=1 and each prescribed gap multiplier L or absolute gap
threshold, one can find infinitely many prime clusters of at least
R+1 primes in a fixed interval of length B followed by a prime-free
interval as long as desired relative to B. Here is the needed
specialization. Choose a fixed admissible tuple H in [0,B], with
cardinality large enough for R+1 primes in
[Maynard's Theorem 3.4](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B49458BB98CB2D9C93ACF3BB09B4B08D/S0010437X16007296a.pdf/dense_clusters_of_primes_in_subsets.pdf#page=4).
For instance multiply consecutive offsets by the primorial of the
tuple size. For each offset in a fixed block immediately after B,
choose a distinct auxiliary prime larger than the last offset and
force compositeness there by CRT, yielding x=b+Qt. This leaves the
forms Qt+b+h (h in H) admissible: at primes dividing Q every such
form is nonzero because its offset differs from the guarded offset,
and at other primes affine rescaling preserves admissibility.
All coefficients are fixed, so Maynard applies with the full
parameter interval as the search window. The guarded values are
strictly greater than their divisor for large t.

Let q be the last prime in the cluster interval and p its actual
next prime. The last R+1 primes through q lie in that interval.
Every fixed driver used up to depth R on the new diagonal is
therefore bounded by B, since every local difference starts with
gaps bounded by B and absolute differences preserve that cap.
With the guard block chosen larger than (R+1)B, the true first gap
is too large for R folds to reach any prescribed bounded height
(the guard block may be made still larger to pay that height).
All those folds just subtract. Moreover, for any fixed modulus M,
the genuine terminal p and the lowered terminal p−2M>q can be kept
on this same subtracting branch over all the first R rows. Their
height difference remains 2M throughout; their residues modulo M
and all these comparison signs agree. For a finite bank of moduli
use their lcm. This proves failure of fixed-depth coalescence even
for lower labels inside a genuine consecutive-prime gap. It says
nothing about their final apices and does not require Dickson.

## Replay

```js
function scan(top,K){
 const s=new Uint8Array(top+1);
 for(let p=2;p*p<=top;p++)if(!s[p])for(let j=p*p;j<=top;j+=p)s[j]=1;
 let A=new Int32Array(K+1),B=A.slice(),n=2,q=3;
 A[0]=3;A[1]=1;
 let alternatives=0,checked=0,width=[0],late=[0],nonbinaryDriver=[0];
 for(let p=5;p<=top;p+=2)if(!s[p]){
   let hi=(p-q)/2,lo=1,j=1,last=hi>1?1:0,first=hi===1?1:0;
   alternatives+=hi-1;B[0]=p;B[1]=hi*2;
   for(;j<n-1&&j<K;j++){
     const d=A[j],a=d/2;
     if(d%2)throw Error("driver parity");
     B[j+1]=Math.abs(B[j]-d);
     if(hi<=a){const t=a-lo;lo=a-hi;hi=t;}
     else if(lo>=a){lo-=a;hi-=a;}
     else{hi=Math.max(hi-a,a-lo);lo=0;}
     if(hi>1)last=j+1;
     if(!first&&hi-lo<=1)first=j+1;
     if(a>1&&j>nonbinaryDriver[0])nonbinaryDriver=[j,q,p];
   }
   if(hi>1)throw Error("uncertified "+[p,n,j,lo,hi]);
   if(n-1<=K&&A[n-1]!==1)throw Error("previous wall");
   if(n<=K)B[n]=1;
   if(last+1>late[0])late=[last+1,q,p];
   if(first>width[0])width=[first,q,p,lo,hi];
   checked++;q=p;n++;[A,B]=[B,A];
 }
 return {checked,alternatives,lastPrime:q,width,late,nonbinaryDriver};
}

const v=scan(10000000,256);
if(v.checked!==664577||v.alternatives!==4335417||v.lastPrime!==9999991||
 String(v.late)!=="135,7623439,7623457"||
 String(v.width)!=="126,3826019,3826157,0,1")throw Error("census");
```
