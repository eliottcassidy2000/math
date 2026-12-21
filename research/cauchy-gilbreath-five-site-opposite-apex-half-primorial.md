# Opposite apices at a common phase: the half-width primorial is asymptotically sharp

Extend [Neményi's first eleven collars](https://github.com/eliottcassidy2000/math/blob/4567dd82d5e9de39620bf0c0518c318f1c4a255b/research/nemenyi-gilbreath-five-site-collar-opposite-apex-minimum-drift.md). At r>=2 use the adaptive length n=5r+[0,2,1,0][r mod 4] and available selector addresses S={2,7,...,5r−3}. Let
```
T = min_(y in S) max(y+1,n−y),
Q = product of odd primes p<T.
```
Then the least drift which admits both literal apex bits at one shared phase lies between Q and `(1+#odd primes in [T,n])*Q`. In particular its log is `(1/2+o(1))*n`, compared with `(1+o(1))*n` for the full family. These are local admissibility statements.

## Proof

If an odd p<T does not divide the drift, normalize the baseline offsets to the indices 0,...,n−1. Every residue mod p is covered. The only way to remove a residue from this cover is to raise all copies at that residue. Two indices distance p apart cannot both be selectors unless p=5; for p=5 the five-site model either does not avoid a residue or forces every selector, so cannot give two apices. For all other odd primes a removed residue must be a singleton at some y in S with n−p<=y<=p−1. The definition of T rules this out. Thus Q is necessary (p=5 is included for r>=2).

For an upper bound, choose a central selector y attaining T, and independently vary just the first selector f=2. The adaptive collar always has 2 as a binary submask of n−1 (n is 0 or 3 mod 4), so that bit changes the literal apex. The two tapes both raise y and agree elsewhere except at f. These selectors are distinct for r>=2.

At any active odd prime T<=p<=n, the deletion at y opens the unique hole at y in the joint set, because y is originally a singleton. With t the inverse drift mod p, the two extra residues are y+t and f+t. The former cannot refill y. Accordingly the only forbidden nonzero drift class at p is `M(y−f)=1 mod p`. If f and y coincide modulo p there is no forbidden class. At p=n+1, when it is odd prime, filling both holes y and n requires `2y−f=n mod p`; with f=2 this would require y=(p+1)/2, which is 1 mod 5 because the only even adaptive widths are 0 mod 20. No such selector exists. Larger primes have more residues than the n+1 points in the joint list.

Write M=kQ. Each prime in [T,n] forbids at most one multiplier in the range 1 to H+1, where H counts those odd primes: H+1<=T for n>=11, since T>=ceil((n+1)/2) and odd primes are at most the odd positions in [T,n]. Therefore at least one multiplier works. The prime number theorem applied to T=n/2+O(1) proves the logarithmic claim. In contrast, the full family contains the all-zero word and requires the whole primorial through n; twice that primorial always suffices by the [full-family wheel result](https://github.com/eliottcassidy2000/math/blob/c3d9861463b6fb8eda0441300c39d06bfa6f9563/research/hadamard-gilbreath-five-site-apex-wheel-phase-and-forced-primes.md#exact-least-common-drift-for-the-entire-adaptive-family).

## Exact finite extension

Q itself works for **every r from 2 through 600**. Up to r=600, a single common raised selector suffices at Q except r=411 and r=437; a second common raised selector repairs both. At r=411 use free address 2 and common raises (1027,647); at r=437 use free address 2 and common raises (1092,952). Here addresses are actual tape sites, not selector indices. At r=15 the first selector cannot work with one common raise at Q, but choosing the visible last selector 72 works. These finite statements do not say that Q suffices at arbitrary width.

The following check computes the exact covering condition for the union of the two tapes. At an active prime p different from 5, the possible missing residues are the baseline holes and the deleted singleton y's; the union refills them only by a translated raised mark or translated free selector. At p< T the verifier has already forced p|Q.
```js
const witness=(r,lim=2)=>{
 const n=5*r+[0,2,1,0][r%4], S=Array.from({length:r},(_,i)=>5*i+2),P=[];
 for(let p=3;p<=n+1;p+=2){let d=3;for(;d*d<=p&&p%d;d+=2){}if(d*d>p)P.push(p);}
 const T=Math.min(...S.map(y=>Math.max(y+1,n-y))), F=P.filter(p=>p<T||p===5), s=F.reduce((x,p)=>x*BigInt(p),1n), A=P.filter(p=>p>=T&&p!==5);
 const V=S.filter(i=>(i&(n-1))===i), C=S.filter(y=> Math.max(y+1,n-y)<=(A[0]??n));
 const mod=(u,p)=>(u%p+p)%p;
 const R=A.map(p=>{let b=Number(s%BigInt(p)),t=0;if(b)for(t=1;b*t%p!==1;t++);return [p,t];});
 function fits(f,Y){return R.every(([p,t])=>{if(!t)return true;const m=n-p;
   for(const j of [...Y,...(p>n?[n]:[])])if(j>=m&&j<p&&![...Y,f].some(y=>mod(y+t,p)===j))return true;
   return false;
 });}
 for(let d=1;d<=lim;d++)for(let y of C)for(let f of V)if(f!==y){
   if(d===1){if(fits(f,[y]))return {n,T,f,Y:[y]};}
   else for(let x of S)if(x!==y&&x!==f&&fits(f,[y,x]))return {n,T,f,Y:[y,x]};
 }return null;
};
let two=[];
for(let r=2;r<=600;r++){
 const w1=witness(r,1),w=w1||witness(r,2);
 if(!w)throw Error(r);
 if(!w1)two.push(r);
}
if(two.join()!=="411,437")throw Error(two);
console.log(two,witness(411),witness(437));
```
