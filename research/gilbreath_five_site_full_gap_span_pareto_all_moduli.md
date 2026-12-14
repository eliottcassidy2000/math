# The full gap–span frontier for five-site capped collisions

The [sharp largest-gap theorem](https://github.com/eliottcassidy2000/math/commit/aeba7654654f5b2566338888957ebcd2ad0d5cc3) optimizes raw height; the [dyadic span theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/2249a0b2d5695778f083c4ad01dcdffbfbea42ab/abstract-concepts/gilbreath-five-prime-collision-exact-diameter-and-gap-tradeoff.md) optimizes the larger numerical span. The exact residue filter gives their **entire joint Pareto frontier**, including the previously unclassified nondyadic matching moduli.

Let the matching prime-site modulus M=4s be divisible by eight, put m=M/2=2s, and consider positive four-half-gap words, individually admissible as five prime sites. They must match in ordered residues modulo M after aligning their starting residues, have both penultimate rows in {0,2}², and have opposite apices 0 and 2. Let H be the greater maximum half-gap and S be the greater **physical** span. Report the frontier in coordinates (H−m, (S−2M)/2):
```
 s=2 (M=8)                       (2,4)
 s=4 (M=16)                      (1,4)
 s>=6 and s=0 mod 3              (1,4)
 s>=6 and s=2 mod 3              (2,8)
 s>=6 and s=1 mod 15             (1,10), (3,8)
 all other s>=6 with s=1 mod 3   (1,8)
```
The two-pair row has **no** middle Pareto point: allowing H=m+2 does not improve the minimum span 2M+20, even though the next step H=m+3 buys span 2M+16. The mod-64 tradeoff is an instance. For M divisible by 12 as well as 8, the larger-span optimum instead drops to 2M+8, with no tradeoff. These are exact admissible template statements and unconditional necessary bounds for actual interior prime windows. Except for known realized witnesses, upper attainments on primes use Dickson.

## Exhaustion with a fixed-size tail certificate

A Pareto point cannot have half-span above 2m+10. Indeed the replay below finds a point at the known sharp cap H=m+1 unless m=1 mod 3, when it finds one at H=m+2, all with larger half-span at most 2m+10. So everything outside that span cutoff is dominated. The m=4 exception also has H=m+2 by the known dyadic theorem.

For m≥8, the [exact key classification](https://github.com/eliottcassidy2000/math/commit/07d88b11ac946e49fb86a1d6a9e57e37bdb540c9) forces the signed middle step y to satisfy 2y=±2 modulo m. At m=4 the same necessity holds: middle-sign reversal preserves the two sheets, a variable end requires both distance 0 and distance 2, and crossing to the opposite sheet then gives 2y=±2 modulo 4. Use the actual integer y and choose the other two signed steps as x=±(|y|+u), z=±(|y|+v), with u,v in {−2,0,2} and nonnegative magnitudes. The apex is 2 precisely if exactly one of u,v vanishes. The gap-shape offsets are (0,x,x+y,x+y+z); all four actual gaps equal these offsets plus their first half-gap a. Bucket by (x,y,z) modulo m and apex.

In each bucket match a zero row to a two row. Their first half-gaps differ by km. The larger half-span cutoff bounds |km| by 2m+6, since a positive gap is between 1 and the cutoff minus three. For each k the least jointly positive a is a maximum of two affine lower bounds. Only the first 15 consecutive integers from it need inspection: individual admissibility is determined by the gaps modulo 3 and 5, and any later representative of the same class increases both coordinates. Test that the five cumulative sites do not cover all classes mod 3 or mod 5 (scaling the cumulative half-gaps by 2 is a unit there). Other odd primes are bigger than the number of sites.

For fixed s modulo 15 the entire candidate ordering stabilizes at s≥256. Indeed |y|≤4s+10 and y has the form alpha*s±1 with |alpha|≤4 there. The signed endpoints have constants of absolute value at most 3, so the gap offsets have constants bounded by 7 and their summed constant by 14. Joint positivity constants are bounded by 8, and the trials through fourteen extra integers by 22. Thus a candidate half-span expression has constant of absolute value at most 102; differences of such expressions have constants of absolute value at most 204, so unequal slopes cannot cross at s≥256. Gap comparisons have still smaller constants. Congruence comparison modulo 2s of two steps is stable there: their constants must agree and their slope difference must be even. All residue and dominance decisions therefore depend only on s mod 15 for the even s in this range. Test one full set of 15 representatives, and every smaller even s directly.

## Why individual admissibility suffices for the pair template

Choose the separation of the two starting sites to be a sufficiently large multiple of M. At each odd small prime dividing M the two cumulative site sets already agree modulo that prime, so the same omitted residue works. At primes not dividing M choose the separation modulo that prime by CRT to align an omitted residue of each set (this includes 7). Larger primes cannot be covered by the union of ten sites. Guard the unprescribed sites inside the two disjoint intervals by distinct new large primes, using the standard CRT isolation and one further translating parameter. This is an unconditional admissible construction of ten prescribed prime forms; simultaneous primality and actual consecutive windows then follow only under Dickson. No bound here concerns the prime-3 apex.

## Two real nondyadic optimum witnesses

At M=24 the two lists below have half-gaps (6,1,8,1) and (6,1,8,13), so H=13 and larger physical span 56. At M=40 the half-gaps are (1,12,3,12) and (21,12,3,12), giving H=21 and larger physical span 96. These attain both objectives, unconditionally. They were found in a sieve through two million, then certified by the independent trial division code below.

## Replay

The search computes exactly the admissible part under the span cutoff, then drops dominated pairs. It checks all 127 even s below 256 and one representative for each of the fifteen stable classes.
```js
function scan(s,B=10){
 const m=2*s,lim=2*m+B,mod=(x,l)=>(x%l+l)%l,all=new Map();
 for(const y0 of [1,m/2-1,m/2+1,m-1])for(let y=y0+Math.ceil((-lim-y0)/m)*m;y<=lim;y+=m){
  const h=Math.abs(y);
  for(const dl of [-2,0,2])for(const dr of [-2,0,2])for(const sx of [-1,1])for(const sz of [-1,1]){
   if(h+dl<0||h+dr<0)continue;
   const x=sx*(h+dl),z=sz*(h+dr),r=[0,x,x+y,x+y+z],sum=r.reduce((a,b)=>a+b,0),low=1-Math.min(...r),high=Math.max(...r);
   if(4*low+sum>lim)continue;
   const key=[x,y,z].map(v=>mod(v,m)).join(",");let rows=all.get(key);if(!rows)all.set(key,rows=[[],[]]);
   rows[Number((dl===0)!==(dr===0))].push({r,sum,low,high});
  }
 }
 const ok=a=>[3,5].every(p=>{let w=0,b=1;for(const g of a){w=mod(w+g,p);b|=1<<w;}return b!==2**p-1});
 const best=new Map();
 for(const [L,R] of all.values())for(const u of L)for(const v of R)for(let k=-Math.floor((lim-4)/m);k<=Math.floor((lim-4)/m);k++){
  const D=k*m,low=Math.max(u.low,v.low-D);
  for(let i=0;i<15;i++){
   const a=low+i,S=Math.max(4*a+u.sum,4*(a+D)+v.sum);
   if(S>lim)break;
   const A=u.r.map(x=>x+a),C=v.r.map(x=>x+a+D);
   if(!ok(A)||!ok(C))continue;
   const H=Math.max(a+u.high,a+D+v.high);
   if(!best.has(H)||S<best.get(H).S)best.set(H,{S,A,C});
   break;
  }
 }
 let record=Infinity, out=[];
 for(const [H,t] of [...best].sort((a,b)=>a[0]-b[0]))if(t.S<record){record=t.S;out.push({h:H-m,z:t.S-2*m,...t})}
 return out;
}
let checked=0;
for(let s=2;s<286;s+=2){
 const expect=s===2?[[2,4]]:s===4?[[1,4]]:s%3===0?[[1,4]]:s%3===2?[[2,8]]:s%15===1?[[1,10],[3,8]]:[[1,8]];
 const got=scan(s).map(x=>[x.h,x.z]);
 if(JSON.stringify(got)!==JSON.stringify(expect))throw Error([s,got,expect]);checked++;
}
console.log(checked);
```

```js
const witnesses=[
 [24, [2099,2111,2113,2129,2131], [248627,248639,248641,248657,248683],13,56],
 [40, [1670831,1670833,1670857,1670863,1670887], [1963471,1963513,1963537,1963543,1963567],21,96]
];
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
for(const [M,A,B,H,S] of witnesses){
 for(const P of [A,B]){
  let Q=[];for(let p=P[0];p<=P.at(-1);p++)if(prime(p))Q.push(p);
  if(String(P)!==String(Q))throw Error("not consecutive");
 }
 if(A.some((p,i)=>(p-B[i])%M))throw Error("residues");
 const G=[A,B].map(P=>P.slice(1).map((x,i)=>(x-P[i])/2));
 if(Math.max(...G.flat())!==H||2*Math.max(...G.map(g=>g.reduce((x,y)=>x+y,0)))!==S)throw Error("frontier");
 const pair=G.map(g=>{for(let t=0;t<2;t++)g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));return g});
 if(pair.flat().some(x=>x!==0&&x!==2)||Math.abs(pair[0][0]-pair[0][1])===Math.abs(pair[1][0]-pair[1][1]))throw Error("cap");
}
```
