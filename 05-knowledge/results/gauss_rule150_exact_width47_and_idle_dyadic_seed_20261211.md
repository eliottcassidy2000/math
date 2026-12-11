# The exact moving Rule 150 horizon at width 47 is 27

An unused final tick at width 23 is a better dyadic seed than a contemporaneous reset. The 13 physical reads

    3, 3, 16, 16, 16, 12, 12, 12, 12, 6, 12, 12, 9

recover the state **at time 13**, one tick after the last read at time 12. They do not recover at time 12, consistent with [Kaczynski's exact 14-read contemporaneous lower bound](kaczynski_rule150_moving_horizon_exact_width23_20261211.md).

Double each site and read it twice, then read site 1 at time 26. This gives **27** contemporaneous reads at width 47, and the lower bound below proves optimality even for adaptive motion. Iterating [Hadamard's dyadic lift](hadamard_additive_physical_tap_dyadic_schedule_lift_20261211.md) then gives

$$
T \le 7B/4-1,\qquad h=3B-1,\quad B \text{ a power of two},\ B\ge16.
$$

At width 191 this is **111 reads**, down from 119. The larger-width schedules are upper bounds, not claims of optimality.

## Why the idle tick lifts

Use the polynomial state A=F₂[X]/F_n(X+1) with F_0=0, F_1=1, F_(i+1)=Y F_i+F_(i-1), Y=X+1. At width h=n−1 the physical read at site i and time j is X^j F_i(Y); recovering the state at time t asks for the ideal X^t A inside the row span. The base schedule spans X^13 A, checked directly on the path operator.

In A'=F₂[X]/F_(2n)(Y) put J=Y A'. Hadamard's identity F_(2i)(Y)=Y F_i(Y)^2 identifies the even and odd slots with the two halves of J via (u,v)↦Y(u²+Xv²). The paired reads therefore span X^26 J. Site 1 at time 26 is X^26 and is nonzero modulo J. Since X is a unit in A'/J, the desired ideal X^26 A' is spanned by this bridge and X^26 J. That yields the required contemporaneous schedule.

## Width 47: a nine-read obstruction for every putative 26-row schedule

Now F_48(X+1)=X^32(X+1)^15, by four doublings from F_3(X+1)=X². Recovering at the final tick of a 26-row schedule requires the ideal X^25 A', of dimension 22. Thus the projection of all read rows modulo X^25 has rank at most 4.

Enumerate the projected spans reachable in the first nine time slots, capping rank at four. Whenever a span has rank four, it can no longer grow, so discard it immediately if any remaining one of those nine slots has no site whose projected read is in the span. The exact successive counts are

    47, 2156, 98120, 8384, 628, 108, 18, 12, 12.

All twelve surviving spans have rank four. For each span collect *every* full physical row allowed in slots 0 through 8 by membership in that span. Direct elimination shows that their union still spans just four dimensions, for every one of the twelve cases. Thus the first nine observations have full rank at most four. The remaining seventeen observations add at most seventeen dimensions; the full rank is at most 21, less even than the desired ideal's dimension 22.

This is a prefix certificate, not a search over complete schedules. Any shorter decoder would extend to one at time 25 by taking arbitrary extra reads and evolving its recovered state forward. For adaptive decoding fix a branch with zero readings (and the fixed exterior streams); failure of row containment gives a nonzero difference with the same readings on that branch. The finite-seed realization is the same exterior-control argument as in the width-23 proof.

## Exact replay

The upper witness is checked directly in the physical path coordinates at widths 23 through 383. The lower replay uses polynomial residues only to enumerate candidate nuisance spaces, then physical rows for the decisive rank.

```js
{
const idle=[3,3,16,16,16,12,12,12,12,6,12,12,9];
function check(h,s,time){
 const M=(1n<<BigInt(h))-1n, B=new Map();
 const put=x=>{while(x){const p=x&-x,b=B.get(p);if(b)x^=b;else{B.set(p,x);break}}};
 let basis=Array.from({length:h},(_,i)=>1n<<BigInt(i));
 for(let j=0;j<=time;j++){
  if(j<s.length)put(basis[s[j]-1]);
  if(j<time)basis=basis.map(x=>((x<<1n)^x^(x>>1n))&M);
 }
 const on=B.size;for(const x of basis)put(x);
 return [on,B.size];
}
console.log([23,13,check(23,idle,13)]);
let s=idle;
for(let h=47;h<=383;h=2*h+1){
 s=s.flatMap(x=>[2*x,2*x]).concat(1);
 for(const t of [s.length-1,s.length]){const [a,b]=check(h,s,t);if(a!==b)throw Error("span");}
 console.log([h,s.length,check(h,s,s.length-1)]);
}
}
{
const h=47,T=26,c=4,t=T-1,M=(1<<t)-1;
const sites=[];let u=0,v=1;for(let i=0;i<h;i++){sites.push(v);[u,v]=[v,((v<<1)^v^u)&M]}
const R=Array.from({length:T},(_,j)=>[...new Set(sites.map(x=>(x<<j)&M))]);
const val=x=>31-Math.clz32(x&-x),sets=R.map(A=>new Set(A)), V=R.map(A=>A.includes(0)?0:A.reduce((z,x)=>z|(1<<val(x)),0));
const N=V.filter(Boolean).length; const cnt=[];
let spaces=[[0]];
function okay(S,j){
 if(S.length===1<<c){for(let k=j;k<N;k++)if(!S.some(x=>sets[k].has(x)))return false;}
 return true;
}
for(let j=0;j<N;j++){
 const next=new Map();
 for(const S of spaces)for(const x of R[j]){
  let W=S;if(!S.includes(x)){if(S.length>=1<<c)continue; W=S.concat(S.map(y=>x^y)).sort((a,b)=>a-b)}
  const key=W.join(",");if(!next.has(key)&&okay(W,j+1))next.set(key,W);
 }
 spaces=[...next.values()];cnt.push(spaces.length);
}
if(cnt.join()!=="47,2156,98120,8384,628,108,18,12,12")throw Error("prefix scan");
const physicalMask=(1n<<47n)-1n, first=[Array.from({length:h},(_,i)=>1n<<BigInt(i))];
for(let j=1;j<9;j++)first.push(first[j-1].map(x=>((x<<1n)^x^(x>>1n))&physicalMask));
for(const S of spaces){
 if(S.length!==16)throw Error("projected dimension");
 const L=new Map();
 for(let j=0;j<9;j++)for(let k=0;k<h;k++)if(S.includes((sites[k]<<j)&M)){
  for(let x=first[j][k];x;){const p=x&-x;if(L.has(p))x^=L.get(p);else{L.set(p,x);break;}}
 }
 if(L.size!==4)throw Error("full prefix rank");
}
console.log({N,cnt,maxFullPrefixRank:4});
}
```
