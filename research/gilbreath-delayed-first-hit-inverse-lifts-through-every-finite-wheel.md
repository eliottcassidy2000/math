# One inverse absolute-difference row puts a delayed Gilbreath failure through any finite wheel

[Literal dyadic dilation](https://github.com/eliottcassidy2000/math/blob/cafb2fc20454d51293edcc8c36d34b6a404813b1/research/gilbreath-exact-dyadic-time-dilation-and-prime-wheel-obstruction.md) gives arbitrarily late erased first hits at cap six, but its repeated *physical* gaps must grow to survive increasingly many wheel primes. Put the replicated gaps in the first **difference** row instead. Then for each fixed finite odd-prime wheel there is a finite physical cap, independent of the delay, and two increasing label tapes surviving the whole wheel. They share a growing initial segment, one wall remains 1, the other first fails at an arbitrarily late depth, and the entire difference rows eventually agree.

## Precise inverse problem

Fix b a power of two. Seek gap rows (1,g_0,g_1,…), with g_0=2 and all g_j positive even, whose next row is respectively (1,2^b,2^b,4,4,…) or (1,2^b,6^b,4,4,…); here h^b denotes a list of b copies of h. Require the two physical gaps to follow the same path up to and including g_b. The earlier dyadic dilation theorem says the second wall is 3 exactly at physical gap-row times b+2 through 2b+1. The first wall stays 1. Both whole rows first coincide at 2b+2. Add one to these times for depth measured from the labels.

The wheel condition is that all labels, including the two labels around the marked gap 1, are units at the named odd primes. All labels after that gap can be chosen odd. The 1 is a synthetic boundary mark, not a claim that the labels begin with the actual consecutive primes 2,3.

## Uniform construction for every fixed wheel

Enlarge the wheel to include 3 and 5 if necessary. Let Q be its product and choose q equal to Q or 3Q with q≡1 (mod 4). Set C=2q. At every wheel prime p choose a residue r such that
- 1−4r is a nonsquare in F_p;
- r−1, r+2, r−4 and r+6 are nonzero.

This is possible: take r=2 at p=3 and 5, r=3 at p=7, and at p≥11 at least five r have nonsquare discriminant while there are at most four excluded r. The Chinese remainder theorem gives a common r. The nonsquare condition also implies r≠0. Choose the initial label immediately after the marked 1 to be a positive odd representative of r.

Start the physical gaps at 2 and ramp by +2 to C. When the gap is 2(j+1) the current label is r+j(j+1) modulo Q. None of these values is zero at a wheel prime, by the discriminant condition. The ramp uses q−1 transitions of size 2, ending at state (r,C) since q≡0 (mod Q). For h=+2, −4, or +6 the four-gap loop
```
C, C+h, C, C−h     then return to C
```
uses four consecutive difference marks |h|. The label residues are r,r,r+h,r+h, and the loop restores r. Thus for every dyadic b≥q−1 and b≥4, extend the ramp by size-2 loops to exactly b transitions. The two tapes then take exactly b transitions in the size-2 or size-6 loop and finally repeat the size-4 loop forever. Every physical gap is at most **2q+6**, independently of b.

## Sharp smaller caps on the first four wheels, for this inverse problem

For every dyadic b≥8 the exact caps, in order, are:

| Wheel primes | Sharp physical cap |
| --- | ---: |
| 3 | 12 |
| 3,5 | 22 |
| 3,5,7 | 50 |
| 3,5,7,11 | 98 |

The proof is an exact finite-state orbit, not a sample along successive b. Keep the pair (r,g) of label residue **before** physical gap g and g itself. A legal vertex has both r and r+g units; a transition labeled h goes to (r+g,g±h), provided the new vertex is legal. Start states additionally require g=2 and r−1 a unit. Let G be vertices permitting indefinitely many h=4 edges. Repeatedly delete vertices with no surviving outgoing h=4 edge; the fixed point is exactly G by finiteness. At time b, the required common branch point lies in the intersection of (i) the b-step forward image of the start states under h=2, (ii) the b-step backward image of G under h=2, and (iii) the b-step backward image under h=6. Advance this triple of sets until it repeats verbatim. Each of the eight tests (listed cap and two below) enters an exact period-two orbit. At two below, every positive b is rejected. At the listed cap, check the finitely many dyadic b before the orbit and its even phase thereafter. Monotonicity in the cap gives minimality. As a small sanity check, b=4 works on the 3-wheel but fails at the listed caps on the other three.

This rules out any argument that uses only a fixed wheel and some sufficiently large wheel-dependent gap cap to exclude these synthetic wall failures. It does not give actual consecutive primes, and the analytic construction has an eventually periodic gap tail.

## Replay

```js
function model(P,C){
const Q=P.reduce((a,b)=>a*b,1), ok=x=>P.every(p=>x%p);
const st=[], id=new Map();for(let r=0;r<Q;r++)if(ok(r))for(let g=2;g<=C;g+=2)if(ok((r+g)%Q)){id.set(r*(C+1)+g,st.length);st.push([r,g]);}
const trans={};for(const h of [2,4,6])trans[h]=st.map(([r,g])=>[g-h,g+h].filter(G=>G>=2&&G<=C).map(G=>id.get(((r+g)%Q)*(C+1)+G)).filter(x=>x!==undefined));
let good=new Set(st.keys());while(true){const n=new Set([...good].filter(i=>trans[4][i].some(j=>good.has(j))));if(n.size===good.size)break;good=n;}
let a0=new Set(st.map(([r,g],i)=>g===2&&ok((r+Q-1)%Q)?i:-1).filter(i=>i>=0));
const reach=(word,b)=>{
 let x=new Set(a0);
 for(const h of word)for(let j=0;j<b;j++)x=new Set([...x].flatMap(i=>trans[h][i]));
 return [...x].filter(i=>good.has(i)).length;
};return {reach,st,trans,good,a0};
}

function cert(P,C){
 const {st,trans,good,a0}=model(P,C);
 const pre={}; for(const h of [2,6]){pre[h]=st.map(()=>[]);trans[h].forEach((js,i)=>js.forEach(j=>pre[h][j].push(i)));}
 const step=(a,t)=>new Set([...a].flatMap(i=>t[i]));
 const key=a=>[...a].sort((a,b)=>a-b).join(",");
 let a=a0,v=good,z=good;const seen=new Map(),rows=[];
 for(let b=0;b<4096;b++){
  const k=[a,v,z].map(key).join("|");
  if(seen.has(k))return {pre:seen.get(k),period:b-seen.get(k),rows};
  seen.set(k,b);rows.push([...a].filter(i=>v.has(i)&&z.has(i)).length);
  a=step(a,trans[2]);v=step(v,pre[2]);z=step(z,pre[6]);
 }
 throw Error("period bound");
}

const tab=[[[3],12,4,10,3,[0,1,2]],[[3,5],22,19,20,15,[0,1,0,3,6,6]],[[3,5,7],50,37,48,37,[0,1,0,2,3,18,18]],[[3,5,7,11],98,73,96,73,[0,2,0,7,4,75,353,360]]];
for(const [P,C,t,L,u,rows] of tab){
 const good=cert(P,C),fail=cert(P,L);
 const val=(o,b)=>o.rows[b<o.pre?b:o.pre+(b-o.pre)%o.period];
 if(good.pre!==t||fail.pre!==u||good.period!==2||fail.period!==2||fail.rows.slice(1).some(Boolean)||rows.some((n,i)=>n!==val(good,2**i)))throw Error("exact table");
}
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const primes=[3,5,7,11];
for(const P of [primes.slice(0,1),primes.slice(0,2),primes.slice(0,3),primes]){
 const Q=P.reduce((a,p)=>a*p,1), q=Q%4===1?Q:3*Q, C=2*q;
 const okay=x=>P.every(p=>x%p!==0);
 const r=Array.from({length:Q},(_,i)=>i).find(r=>okay(r-1)&&okay(r+2)&&okay(r-4)&&okay(r+6)&&P.every(p=>!Array.from({length:p},(_,x)=>x).some(x=>(x*x+4*r-1)%p===0)));
 if(r===undefined)throw Error("CRT");
 for(const h of [2,-4,6]){
  const row=[C,C+h,C,C-h,C];let x=r;
  for(let i=0;i<4;i++){if(row[i]<=0||!okay(x))throw Error("unit loop");x+=row[i];}
  if(x%Q!==r||D(row).some(v=>v!==Math.abs(h)))throw Error("loop");
 }
 for(let j=0;j<q;j++)if(!okay(r+j*(j+1)))throw Error("ramp");
}
console.log("Eight exact reach orbits; four ramp and loop certificates");
```
