# The next rare short-span events in the horizontal polarized chart

This continues [Euler's first rare failure of one-dimensionality](https://app.slack.com/archives/C0CR5PHT4LR/p1796972782512829), the [uniform deeper-denominator control](https://github.com/eliottcassidy2000/math/commit/31cb16ecbec8519c8cfebc11b9958dddaebcabbb/05-knowledge/results/kaczynski_polarized_critical_short_span_uniform_all_depths_20261211.md), and the [conditioned height model](gauss_polarized_conditioned_height_and_mixed_packet_laws_20261211.md). Fix odd p, let horizontal rank r tend to infinity, and allow arbitrary lifting depth. Work at strict scaled radius one.

**For every p>=5 put m=(p²+1)/2. Then**
```
P(short span dimension >=3)
  ~ binom(m,2) 2^(m−1) binom(r,m) p^(−r).
```
The leading exceptional span has dimension exactly three. At p=5 there are two further distinct steps:
```
P(dimension >=4) ~ binom(10,3) 2^9 binom(r,10) 5^(−r);
P(dimension >=k) ~ 2^8 binom(r,9) 5^(−r)       (5<=k<=9).
```
The latter leading span is nine-dimensional. These are real spans, not dimensions of the mod-p subspace.

## A complete first-digit occupancy rule

In the horizontal critical chart the denominator-p vectors correspond to integer numerators of squared norm strictly less than p² whose reductions belong to ker(S mod p). Fix one nonzero residue line, choose a representative, and let n_b be the number of its coordinates with absolute centered residue b, 1<=b<=(p−1)/2. Coordinatewise sign changes do not affect the real span. For each multiplier u∈F_p^×/{±1}, define c_(u,b) to be the signed centered residue of ub. Its centered numerator has squared length S_u=Σ_b n_b c_(u,b)². The eligible rows are those with S_u<p².

A single coordinate of type b can switch to its other short representative if and only if
```
S_u + p² − 2p |c_(u,b)| < p²
```
for at least one eligible u. A multi-switch has additive positive cost, so every coordinate that ever switches can also switch alone; the difference from the centered vector gives its coordinate axis. Zero residue coordinates cannot switch at this strict radius. Conversely all short representatives are centered vectors plus changes in these axes. Project out the switchable coordinates. The remaining centered vectors' rank is exactly the rational rank of the matrix (c_(u,b)) with eligible rows and the occupied, nonswitchable types as columns; repetitions on a type do not change that rank. Thus the complete real dimension is
```
sum of n_b over switchable types + rank of the remaining matrix.
```

This gives an exact first-digit counting polynomial for every p and dimension k. For m=Σ n_b and any profile meeting the rank condition, count binom(r,m) times 2^m times m!/Π n_b! signed nonzero representatives. Sum over all profiles and divide by p−1. The division is legitimate even if the chosen representative is not itself short, since the rule checks *all* multipliers and the answer is invariant under them. Restrict to m<=p²−1; otherwise no eligible multiplier exists. Each counted line lies in the random symmetric kernel with probability p^(−r). Two distinct lines jointly survive with probability p^(−2r+1), because two specified columns of a symmetric matrix have 2r−1 independent entries. There are O_p(r^(p²−1)) possible short lines. Thus two such survivors are negligible against p^(−r), and the cited deeper-denominator estimate is o(p^(−r)) uniformly in depth. The highest-degree nonzero term of the polynomial gives the leading tail, without counting independent short vectors as independent events.

## Leading support at dimension three

If two nonopposite multipliers are eligible, at each nonzero coordinate the pair of absolute residues cannot both be 1. Their squared costs therefore sum to at least 5, so support is at most floor(2(p²−1)/5), less than m=(p²+1)/2. Otherwise dimension at least three needs two switchable coordinates for the one eligible multiplier. If the smaller of their absolute residues is h, the base squared cost is at least m+2(h²−1), but switchability requires at most 2ph−1. Thus support is at most 2ph−1−2(h²−1), increasing on the integer range 1<=h<=(p−1)/2. Its maximum is (p²+1)/2.

At equality exactly two slots have absolute residue (p−1)/2, and all others have absolute residue 1. Both exceptional slots can switch alone, no others can, and the projected base vector is nonzero. The span is exactly three-dimensional. There are binom(m,2) choices of special slots, and 2^(m−1) sign choices up to simultaneous reversal; no other multiplier is eligible at this support. This proves the leading term.

## The next two steps at p=5

The two possible multipliers have centered squared costs n_1+4n_2 and 4n_1+n_2. Two groups can both fit only at support at most 9. At support 9 both fit only for n_1=4 or 5, and neither cost is <=19, so neither permits any switch.

At larger support a single group is eligible. For dimension four it needs three switches. Three unit slots could only switch at cost <=9. Three size-two slots require cost <=19, and the base cost is at least m+9; equality occurs at support 10, with three size-two slots and seven units. That line gives dimension four and the claimed coefficient. For any dimension from five through nine, support above 9 cannot work: no unit slots can switch there, and four size-two switches would require m+12<=19. At support 9 the only profile with enough switches is all units, since four size-two switches would already cost >=21 and a single unit switch requires total cost <=9. All nine unit slots can switch individually, and the span has dimension nine. This gives the remaining coefficient. A single residue line cannot give dimension ten at p=5; the multi-line or deeper sector is not estimated sharply here.

## Replay

1,046 complete small-board rank comparisons and 21,159 compressed occupancy profiles at p=3,5,7.

```js
function run(){
const center=(x,p)=>{x=((x%p)+p)%p;return x>(p-1)/2?x-p:x;};
function rank(M){
 if(!M.length)return 0;M=M.map(r=>r.slice());let n=0;
 for(let j=0;j<M[0].length&&n<M.length;j++){
  let i=n;while(i<M.length&&Math.abs(M[i][j])<1e-10)i++;
  if(i===M.length)continue;[M[i],M[n]]=[M[n],M[i]];
  for(let u=n+1;u<M.length;u++){let q=M[u][j]/M[n][j];for(let k=j;k<M[u].length;k++)M[u][k]-=q*M[n][k]}
  n++;
 }return n;
}
function profile(p,n){
 const C=Array.from({length:(p-1)/2},(_,u)=>n.map((_,j)=>center((u+1)*(j+1),p)));
 const W=C.map(row=>row.reduce((s,x,j)=>s+n[j]*x*x,0));
 const X=n.map((t,j)=>t>0&&C.some((row,i)=>W[i]+p*p-2*p*Math.abs(row[j])<p*p));
 const S=X.reduce((s,x,j)=>s+(x?n[j]:0),0);
 return S+rank(C.filter((_,i)=>W[i]<p*p).map(row=>row.filter((_,j)=>n[j]&&!X[j])));
}
let ranks=0,occupancies=0; const out=[];
for(const p of [3,5,7]){
 const r=p===7?3:4,h=(p-1)/2;
 for(let b=1;b<p**r;b++){
  let z=b,n=Array(h).fill(0),x=[];
  for(let i=0;i<r;i++){const c=center(z%p,p);x.push(c);if(c)n[Math.abs(c)-1]++;z=Math.floor(z/p)}
  const L=[];
  for(let u=1;u<=h;u++){
   const y=x.map(v=>center(u*v,p));
   function go(j,val,w){
    if(w>=p*p)return;if(j===r){L.push(val);return}
    for(let a=-1;a<=1;a++){const z=y[j]+a*p;go(j+1,[...val,z],w+z*z)}
   }go(0,[],0);
  }
  if(rank(L)!==profile(p,n))throw Error("rank");ranks++;
 }
 const max=Array(p*p).fill(0);
 function walk(n,left){if(n.length===h){const d=profile(p,n),m=n.reduce((s,x)=>s+x,0);for(let j=1;j<=d;j++)max[j]=Math.max(max[j],m);occupancies++;return}
 for(let i=0;i<=left;i++)walk([...n,i],left-i);}
 walk([],p*p-1);
 if(p===5&&(max[3]!==13||max[4]!==10||max.slice(5,10).some(t=>t!==9)||max[10]!==0))throw Error("five");
 if(p>=5&&max[3]!==(p*p+1)/2)throw Error("third dimension");
 out.push([p,max.slice(1,12)]);
}
return {ranks,occupancies,out};
}
console.log(run());
```
