# Exact linear-time count of extremal eight-gap wheel phases

The [eight-gap phase-density paper](https://github.com/eliottcassidy2000/math/blob/14d9e3eebe7c954b6b7c099a1c02c051b2af2b03/research/gilbreath-eight-gap-antipodal-extremal-phase-density.md) gives p²/48+O(p) shapes per marked extremal phase. The O(p²) test has an **exact O(p) interval formula**. The boundary endpoints matter: for example, at p=13 one branch uses B=13, although it coincides with 0 modulo p. Dropping it gives a wrong count.

## Derivation

Normalize L=1. Put k=4⁻¹ mod p, and now use integers X=[kx]_p and A=[ka]_p in [0,p−1], rather than scaling them by p. Write B=X+2A, D=2X+3A and E=2X+A. The normalized differences of the six forbidden hits from the phase-1 antipode are exactly
```
8[t_i]_p+i−1,
i=0,2,3,4,6,7,
t_i = X, B−k, D−2k, B−2k, X−3k, E−4k,
```
read modulo 8p. This follows by inserting the eight gaps in the [next-prime formula](https://github.com/eliottcassidy2000/math/blob/7b0062eb3d1feaf0507d8286df272617fd8c46cb/research/gilbreath-positive-eight-gap-exact-next-prime-cutoff.md). To put the hits in the positive open semicircle, X ranges from 1 to (p−1)/2, the residues for i=2,3,4 must be at most (p−1)/2, and those for i=6,7 at most (p−3)/2. The last change is the carry due to i−1≥5.

For p=4l+3, k=l+1. Intersecting the X conditions gives 1≤X≤l. The two B conditions allow [2l+2,3l+2] modulo p; since 0≤A≤p−1 this gives the two lifted intervals displayed in the code. On the first B branch the E and D bounds are upper bounds, and on the second both are lower bounds: one sees this using E=(B+3X)/2, D=(3B+X)/2 to select the unique lift of each allowed residue interval. For p=4l+1, k=3l+1 and l+1≤X≤2l. The B interval modulo p is [3l+1,4l+1], **including the residue zero at its upper end**. The same lift calculation makes the first branch lower-bounded and the second upper-bounded in E and D. Each branch is therefore one exact integer interval in A for each X. The other semicircle has identical cardinality by the four-gap rotation, and each shape in the chosen semicircle determines exactly one starting residue at the corresponding marked phase.

## Replay and a shorter experimental formula

The row-count formula below was checked against the uncompressed hit test at every odd p from 11 through 249 (the combinatorial modulo-p computation only uses invertibility of 4). It also matches the shorter expression in the replay through every odd p≤1999. The shorter expression is **not asserted beyond that finite replay**; the interval formula is proved for all primes p≥11. In particular it predicts that the linear coefficient depends on p modulo 4, a finer issue than the previously proved area term.

```js
const mod=(a,p)=>(a%p+p)%p;
function count(p){const k=(1+(p%4===1?3:1)*p)/4;let out=0;for(let x=0;x<p;x++)for(let a=0;a<p;a++){
const b=mod(1-2*x-2*a,p),g=[x,x+b,x+a+b,x+a,x+2*a,x+2*a+b,x+a+b,x+a];
let z=0,ok=true; const f=8*mod(-x*k,p)+1;for(let i=0;i<8;i++){if(i!==1&&i!==5&&mod(8*mod(-z*k,p)+i-f,8*p)>=4*p){ok=false;break}z+=g[i];}out+=ok;}
return out;}
const floor=Math.floor,ceil=Math.ceil;
function fast(p){
 const l=floor(p/4);let n=0;
 for(let X=(p%4===3?1:l+1);X<=(p%4===3?l:2*l);X++){
  const branches=p%4===3?[[2*l+2,3*l+2,false,2*l+1,4*l+3],[6*l+5,7*l+5,true,4*l+4,10*l+8]]:
  [[3*l+1,4*l+1,true,4*l+2,6*l+2],[7*l+2,8*l+2,false,6*l+1,12*l+3]];
  for(const [B0,B1,up,E,D]of branches){
    let lo=Math.max(0,ceil((B0-X)/2)),hi=Math.min(p-1,floor((B1-X)/2));
    if(up)lo=Math.max(lo,E-2*X,ceil((D-2*X)/3));
    else hi=Math.min(hi,E-2*X,floor((D-2*X)/3));
    n+=Math.max(0,hi-lo+1);
  }
 }return n;
}
function simple(p){return (p*p+2*(p%4===1?1:-1)*p-([5,7].includes(p%12)?35:3))/48;}

for(let p=11;p<2000;p+=2){
 if(p<250 && fast(p)!==count(p))throw Error("phase "+p);
 if(fast(p)!==simple(p))throw Error("short formula "+p);
}
```

The [marked phase binomial law](https://github.com/eliottcassidy2000/abstract-structures/blob/4e26799d53f252b9cdd58079db0890fc3d64b7e6/abstract-concepts/gilbreath-even-period-marked-phase-binomial-tail.md) uses unconstrained parity-balanced period shapes; here the actual eight-gap family cuts the shape search into just two integer intervals. The [rooted-cycle register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) preserves the start phase, and the [named CRT-guard cost](https://github.com/eliottcassidy2000/abstract-structures/blob/c8e7fdbaa6ae3bef3e3eedf094edeb17e4881396/abstract-concepts/gilbreath-three-mark-crt-cost-regimes.md) is a separate reminder that a wheel count is not a count of feasible arithmetic realizations.

No unconditional prime-window density or general Gilbreath boundary estimate follows.
