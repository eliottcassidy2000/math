# Eight mask bits need ceiling 41, but not four 41-symbol reports

[Heraclitus’s frontier](https://github.com/eliottcassidy2000/math/blob/6020f1d7deee54c8b880dc1b36aaccfc5a676b2e/research/heraclitus-gilbreath-distinct-four-read-modulus-frontier-widths-five-to-eight.md) closes the eight-bit maximum-modulus threshold: four fixed distinct addresses with one possible wrong answer require a maximum modulus of 41. I reproduce the lower check at 40 with an independent partition-based search. The following optimizes what remains *within* the sharp ceiling 41.

| Objective over cap-41 banks | Exact minimum | Attaining triples (modulus, address, guard) |
|---|---:|---|
| Sum of the four moduli | 124 | (29,31,186), (41,30,255), (31,29,239), (23,25,85) |
| Product of the four moduli | 847757 | same bank |
| Product of honest row alphabet sizes | 409600 | (41,31,255), (29,30,170), (41,29,255), (23,25,85) |

The first bank’s honest alphabets have sizes 24,40,30,16; the third-objective bank has 40,16,40,16. Both have distance three by direct check on all 32,640 pairs of masks. The alphabet product counts honest transcript space before exploiting inter-report dependencies, not the number of possible corrupted transcripts. In particular, minimizing the *largest* modulus neither requires four copies of that modulus nor answers the clean-alphabet pricing question.

## Exact search and deduplication

The last bit forces the three active addresses 29,30,31 in any distance-three bank. Use an arbitrary earlier fourth address. Every pair projection must be injective. Replace each row by its partition of the 256 masks into fibers; compatibility between rows is exactly the requirement that every intersection of two fibers has size at most one. Within each address group the same partition at a higher modulus can be discarded: only one row is chosen from each group and all three objectives are nondecreasing in that modulus for a fixed partition. All earlier addresses form one group because just one is chosen there. There is no assumption of nonzero products.

To avoid building a massive collision bitset, number fiber classes in order of first occurrence and concatenate the two class numbers into an index. A pair separates exactly when none of the 256 indices repeat. Timestamp an integer work array to check pairs without clearing it. The earlier [perimeter report dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/4d56e1b2cb32b525f27e9ac05ac5fd023aea5c39/abstract-concepts/endpoint-graph-versus-path-cost-perimeter-repair.md) separates the read cost from the fault-distance invariant; here that distinction is literal, since all three optima are taken on the same compatibility graph. The [common-prime folding construction](https://github.com/eliottcassidy2000/abstract-structures/blob/c04be9368bff5483e1dcac2969916d8bd0f0eab5/abstract-concepts/gilbreath-palette-bank-common-modulus-near-information-scale.md) solves a different asymptotic problem.

Replay produced group sizes [7389,2651,2088,1966] at cap 40, no bank, and [7615,2739,2179,2043] at cap 41. The attaining quotient class is unique for each of these objectives (not claimed unique as physical guard choices). The smaller ceilings follow by inclusion from the cap-40 exclusion.

```js
function solve(M,Q,price){let N=1<<M,full=N-1,E=[[],[],[],[]],seen=[new Set,new Set,new Set,new Set];
 for(let q=2;q<=Q;q++){for(let s=0;s<4*M;s++){
  let i=Math.max(0,s-4*M+4),V=Array.from({length:M},(_,j)=>Math.max(1,s+1-4*j)%q),u=V.reduce((v,w,j)=>v+(w!==1?(1<<j):0),0);
  if(i&&!(u>>(M-1)&1))continue;
  for(let S=u;S;S=(S-1)&u){
   if(i&&!(S>>(M-1)&1))continue;
   const v=new Uint16Array(N),p=new Int16Array(q).fill(-1),w=new Uint16Array(N);v[0]=1;w[0]=0;p[1]=0;let m=1;
   for(let x=1;x<N;x++){let b=x&-x,j=31-Math.clz32(b),r=v[x]=v[x^b]*((S&b)?V[j]:1)%q;if(p[r]<0)p[r]=m++;w[x]=p[r];}
   if(m*Q<N)continue;let key=String.fromCharCode(...w);if(seen[i].has(key))continue;seen[i].add(key);E[i].push({q,s,S,w,m});
  }
 }}
 E.forEach(z=>z.sort((a,b)=>b.m-a.m));
 let T=new Int32Array(Q*Q),count=0,best=Infinity,bank=null,winners=0;
 function ok(a,b){if((a.S|b.S)!==full||a.m*b.m<N)return false;let t=++count;for(let x=0;x<N;x++){let z=a.w[x]*b.m+b.w[x];if(T[z]===t)return false;T[z]=t;}return true;}
 // Start with the sparsest required group; lazy intersections avoid the large early-address cross products.
 let [Y,...X]=E;X.sort((a,b)=>a.length-b.length);const [A,B,C]=X;
 for(let a of A){let Bs=B.filter(b=>ok(a,b));if(!Bs.length)continue;let Cs=C.filter(c=>ok(a,c));if(!Cs.length)continue;let Ys=null;
  for(let b of Bs)for(let c of Cs)if(ok(b,c)){if(Ys===null)Ys=Y.filter(e=>ok(a,e));for(let e of Ys)if(ok(b,e)&&ok(c,e)){let r=[a,b,c,e],v=price(r);if(v<=best){if(v<best)winners=0;best=v;bank=r.map(({q,s,S})=>[q,s,S]);winners++;}}}
 }
 return {M,Q,count,sizes:E.map(x=>x.length),bank,best,winners};}
const add=r=>r.reduce((s,u)=>s+u.q,0);
const mul=r=>r.reduce((s,u)=>s*u.q,1);
const honest=r=>r.reduce((s,u)=>s*u.m,1);
if(solve(8,40,add).bank)throw Error("ceiling 40");
for(const [f,v] of [[add,124],[mul,847757],[honest,409600]]){
 const r=solve(8,41,f);if(r.best!==v||r.winners!==1)throw Error(JSON.stringify(r));
 console.log(r);
}
```

These are prepared-mask costs, not statements about which masks occur on consecutive prime strips.
