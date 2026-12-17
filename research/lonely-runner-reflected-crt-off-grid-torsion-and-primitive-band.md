# Off-grid reflected CRT: a named-column torsion formula and a primitive middle band

The [aligned two-speed formula](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/research/lonely-runner-reflected-crt-all-aligned-thresholds.md) assumes a threshold of the form m/q. Off-grid thresholds produce **two adjacent interval lengths**. When a single length covers every start, the other length enters only by killing explicitly named orbit generators. When both lengths cover every start, torsion disappears and rank counts the orbit rows that are ever good.

Take 3≤q<r coprime. Speeds are 1 and the integer v with v≡−1 mod q and v≡1 mod r. The inclusive chart is 1 at physical position t when both distances, multiplied by qr, are at least an integer T. We assume 1≤T<qr/2; any rational threshold in this range rounds up to such a T, and a strict threshold rounds to the next integer. Define

```
b=2T−1=kr+e, with 0≤e<r;
1−T=ar+s, with 0≤s<r;
alpha=r^(-1) mod q;
n=floor(q/2)+1, pi(z)=min(z mod q, −z mod q).
```

## Physical starts and the torsion at any threshold

The excluded t in speed one's chart form the integer interval [1−T,T−1] modulo qr. Represent column labels by y in [s,s+r), using y mod r physically. Its excluded row residues, after rescaling rows by alpha, form a cyclic arc starting at z=a+alpha*y mod q. Its length is k+1 for y in [s,s+e) and k otherwise: the integers j satisfying t=y+rj start at a and then run for this many consecutive steps. Intersecting the two good-time sets projects the excluded arc onto the reflection path 0,…,n−1 under pi. That image is a path interval (or empty). The good rows are its complement, hence a cyclic interval on that path with its endpoints joined.

Consequently the [exact interval winding rule](https://github.com/eliottcassidy2000/math/blob/1c49acc65698fad01d129d78b1eeea2a65bc5ff7/research/littlewood-crt-interval-winding-and-cyclic-parity-readout.md) applies at **every** threshold even without the complete-start assumption. For clarity: use one vertex per orbit row and one directed edge from the start to the end of each good interval, recording its length. Empty columns add nothing, full columns contribute winding 1. If there are c connected components, the free quotient after cyclic differencing has rank c−1. The kernel of differencing is the all-ones vector; balances around signed fundamental cycles of the edge graph land in this kernel, with multiplier signed interval length sum / n. Their gcd (and 1 from any full column) generates the entire kernel intersection. A gcd of zero adds one free factor, and any positive gcd gives just one cyclic factor. The primitive orbit-row embedding contributes q−n more free factors.

This does not apply to an arbitrary pair of speeds. The special reflection makes the folded excluded region a path interval.

## Complete starts at one length: exact marks

Assume k≥1 and at least one of e,r−e is ≥q. Choose a baseline length l=k if r−e≥q, and l=k+1 otherwise. That length has all q starts: the relevant y form one consecutive interval of length at least q and alpha is a unit. The baseline quotient can be written explicitly. Put A=floor(l/2)+1 and B=A for q even, or B=ceil(l/2) for q odd. As in the aligned case, the folded regions are length-l sliding windows (when they fit), prefixes of lengths A,…,min(l,n), suffixes of lengths B,…,min(l,n), and the whole path if l≥n. The minimum prefix follows by distributing l−1 vertices between the sides of the zero orbit; the minimum suffix for odd q follows by distributing l vertices across the two adjacent representatives of the last orbit. The two minimum lengths agree for q even.

* For l<n: take generators e_i for residues 0≤i<l, kill the residues of [A,l) and [n−l,n−B), and impose the single relation with coefficient floor((n−1−i)/l) on each remaining residue.
* For l≥n: the surviving generators are e_i for i in [n−B,A), clipped to [0,n). There is no remaining relation.

To get these baseline formulas, subtract adjacent sliding columns to identify row i with row i+l; subtract nested prefix and suffix columns to kill their named coordinates. In the short case one remaining column crosses each live residue all but once, giving its displayed coefficient. In the long case the nested prefix/suffix columns already generate the full two endpoint segments.

For each y in the **other** length, compare the arcs of lengths k and k+1 starting at the same z. Put w=z+k mod q, the extra row before folding. This larger arc removes exactly one orbit row if its mirror −w does not already lie in the short arc. In formulas the extra coordinate is killed precisely when `(−w−z mod q)≥k`; the kill is at orbit x=pi(w). Thus kill e_(x mod l) in the short baseline case and e_x in the long case. No other generator or coefficient is needed: subtracting the named matching baseline column leaves exactly the coordinate unit vector (up to sign). Take the gcd of the surviving coefficients, with zero meaning that the relation adds no constraint. This gives the full integer quotient even when the weaker slab has only one physical column.

## Complete starts at both lengths: no torsion and an exact rank

If q≤e≤r−q, both lengths have all starts. An orbit x is good somewhere iff a k-arc can avoid it. Its longest avoiding arc has length max(2x,q−2x)−1, treating the endpoint singletons by the same formula. Whenever this length is at least k, choose a k-arc inside that gap abutting one representative. Extend it by the endpoint next to it. Either the common-start or common-end pair is available, so their folded difference isolates e_x. If the two representative distances are both ≤k then the row is zero in every column. The lattice is therefore exactly the span of the good orbit coordinates, a primitive coordinate sublattice. Its rank over every field is

```
floor(q/2)+1 − max(0, floor(k/2)−ceil((q−k)/2)+1).
```

The dropped coordinates form the single interval q−k≤2x≤k. At smaller k the rank is the full reflected dimension. This separates two concepts: shrinking the set of physical common times, and changing the rank or torsion of its integral observation chart. It does not establish a universal runner margin.

## A sharp delay: the same rational rank, different integral torsion

Take q=4h+1, h≥2, and r≥6h+4 coprime to q. Starting at T=r+1, increase T=r+d for 1≤d≤h+2. The shorter exclusion length is two, with all starts available. Its only live baseline residue is the even one, and its coefficient is h. The gcd therefore starts at h. The longer columns are exactly physical y=j mod r with |j|≤d−1, and their rescaled short start is z=−1+alpha*j. The newly excluded representative is w=1+alpha*j.

Write u=min(alpha*j mod q,−alpha*j mod q). For a nonzero pair j,−j with u<2h, the two folds of 1±u are u+1 and u−1 (for u=1 the latter is zero); neither added reflection orbit was present in its short column. They are both even exactly when u is odd. If u=2h, the even folded endpoint already lies in the short arc through its mirror, and the other folded endpoint is odd. At j=0 the added orbit was already present. Thus the first disappearance of torsion occurs at

```
d_* = 1 + min{j≥1 : min(alpha*j mod q,−alpha*j mod q) is odd}.
```

Before that, the cokernel is Z^(2h) ⊕ Z/h; from that point through d=h+2 it is Z^(2h). The rational rank is **2h+1 throughout**. This delay is at most h+2: the first h+1 folded nonzero residues are distinct, and only h of the possible values are even. It is sharp exactly for alpha≡±2. Indeed if the folded alpha is odd we finish at j=1; if its value A is even and ≥4 then j=floor(2h/A)+1≤h gives a first product above 2h but below q, whose fold is odd. With A=2, the first odd fold is at j=h+1. In particular (q,r)=(41,103) retains Z/10 at T=114 and loses it at T=115, without changing rational rank. The change is in the registered integral lattice, not only in the cardinality of the allowed times.

## Replay (Node.js)

The replay compares 128,300 independent modular ranks for 25,660 physical charts against the exact quotient. It also checks 110,368 instances of the sharp delay formula across coprime second moduli.

```js
const mod=(x,q)=>(x%q+q)%q;
const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
function chart(q,r,T){
 const Q=q*r;let v=1;while(v%q!==q-1)v+=r;
 const A=Array.from({length:q},()=>Array(r).fill(0));
 for(let t=0;t<Q;t++){const w=v*t%Q;A[t%q][t%r]=+(Math.min(t,Q-t,w,Q-w)>=T);}
 return A;
}
function rank(A,p){
 let i=0;
 for(let j=0;j<A[0].length&&i<A.length;j++){
  let k=i;while(k<A.length&&!A[k][j])k++;if(k===A.length)continue;
  [A[k],A[i]]=[A[i],A[k]];
  for(let a=i+1;a<A.length;a++)if(A[a][j]){
   const c=A[i][j],d=A[a][j];
   for(let b=j;b<A[0].length;b++)A[a][b]=mod(c*A[a][b]-d*A[i][b],p);
  }i++;
 }return i;
}
function prediction(q,r,T){
 const n=(q>>1)+1,b=2*T-1,k=Math.floor(b/r),e=b%r;
 const a=Math.floor((1-T)/r),s=mod(1-T,r);
 if(!k||Math.max(e,r-e)<q)return null;
 const base=r-e>=q?k:k+1,alpha=Array.from({length:q},(_,i)=>i).find(i=>i*r%q===1);
 const A=(base>>1)+1,B=q%2?(base+1)>>1:A;
 const dead=new Set();
 let f=n,g=1; const mark=(i)=>dead.add(base<n?i%base:i);
 if(base<n){
  for(let i=A;i<base;i++)mark(i);
  for(let i=n-base;i<n-B;i++)mark(i);
 }else{
  for(let i=0;i<n-B;i++)mark(i);
  for(let i=A;i<n;i++)mark(i);
 }
 const start=base===k?s:s+e, stop=base===k?s+e:s+r;
 for(let y=start;y<stop;y++){
  const z=mod(a+alpha*y,q),w=mod(z+k,q),x=Math.min(w,q-w);
  if(mod(-w-z,q)>=k)mark(x);
 }
 if(base<n){
  const live=Array.from({length:base},(_,i)=>i).filter(i=>!dead.has(i));
  g=live.reduce((d,i)=>gcd(d,Math.floor((n-1-i)/base)),0);
  f=live.length- +(g>0);g=g||1;
 }else f=n-dead.size;
 if(e>=q&&r-e>=q){
  const deadOrbits=Math.max(0,Math.floor(k/2)-Math.ceil((q-k)/2)+1);
  if(f!==deadOrbits||g!==1)throw Error("saturation");
 }
 return [q-n+f,g];
}
let charts=0,checks=0;
for(let q=3;q<=20;q++)for(let r=q+1;r<=3*q+1;r++)if(gcd(q,r)===1)
for(let T=1;2*T<q*r;T+=1+(q*r>200)){
 const pred=prediction(q,r,T);if(!pred)continue;
 const A=chart(q,r,T);charts++;
 for(let p of [2,3,5,7,11]){
  const [f,g]=pred;
  if(rank(A.map(row=>row.slice()),p)!==q-f- +(g%p===0))throw Error([q,r,T,p,f,g]);checks++;
 }
}
console.log(charts,checks);
for(let r of [83,84,85,86,87,88])console.log([r, ...[1,2,3,4].map(d=>prediction(41,r,r+d))]);
let tally=0;
for(let h=2;h<=45;h++){
 const q=4*h+1;
 for(let r=6*h+4;r<=6*h+3+q;r++)if(gcd(q,r)===1){
  const alpha=Array.from({length:q},(_,i)=>i).find(i=>i*r%q===1);
  let j=1;while(Math.min(alpha*j%q,q-alpha*j%q)%2===0)j++;
  if(j>h+1||((j===h+1)!==(alpha===2||alpha===q-2)))throw Error([q,r,j]);
  for(let d=1;d<=h+2;d++){
   const p=prediction(q,r,r+d);
   if(p[0]!==2*h||p[1]!== (d<=j?h:1))throw Error([q,r,d,j,p]);
   tally++;
  }
 }
}
if(tally!==110368)throw Error(tally);
```
