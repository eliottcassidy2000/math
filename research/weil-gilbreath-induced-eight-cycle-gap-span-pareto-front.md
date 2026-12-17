# Two sharp gap–span optima for induced eight-site rainbow guards

For eight distinct ordered half-slot addresses v_0=0<...<v_7=H, join a pair if its distance is **prime and strictly greater than H/2**. Require that the entire graph is an induced eight-cycle with eight pairwise distinct prime labels. Require also that the eight addresses miss a residue at every odd prime. Write B=max(v_(i+1)−v_i).

The exact Pareto frontier of (B,H), minimizing both coordinates, is **(61,181) and (83,173)**. Thus the sharp largest ordinary gap is 122, as found independently in the [eight-site cap replay](https://github.com/eliottcassidy2000/math/blob/977aefaa88ee895f418d2b9b3852905a9b2af41f/research/gilbreath-induced-eight-cycle-sharp-gap-cap-122.md), whereas the sharp ordinary span is 346. Needing span 346 forces largest gap at least 166. This is not the earlier [137 span](https://github.com/eliottcassidy2000/math/blob/d9cc5e96a0973920d464bf4e4267e6af8b66a418/research/gilbreath-two-hit-first-rainbow-cycle-spans-6-8-10.md), which allows extra eligible edges.

## Reduction to two ranked shores

Eight distinct prime labels imply H>=19, hence all eligible labels are odd and different from 3. Edges go between the strict halves of the span; a midpoint site would be isolated. Each shore has four sites since the connected cycle is bipartite. Modulo 3 only two residues occur because the sites are wheel admissible; eligible edges switch between them. They also switch parity. Each shore is therefore constant modulo 6, and the six internal gaps are positive multiples of 6. The middle gap g is 1 or 5 modulo 6. For actual consecutive odd primes all larger than 3 the same argument applies in half-slot coordinates; the sole eight-odd-prime window starting at 3 has half-span 10 and cannot contain eight distinct prime labels.

Let A=(0,a_1,a_2,a_3) measure from the innermost left vertex backwards and B'=(0,b_1,b_2,b_3) measure from the innermost right vertex forwards. The cross distances are exactly g+a_i+b_j and H=g+a_3+b_3. Build the whole thresholded prime-distance matrix before requiring degree two, distinct lengths, a single component, and the wheel check at 3,5,7. No same-shore eligible edge is lost: an accepted degree-two board forces both named shores into the strict halves. Coverage in the replay is exhaustive since moduli above eight automatically miss a residue, and reflecting the full word exchanges the named shores.

## Two cuts suffice for the entire frontier

The B<=61 search leaves one placement up to reflection, (0,6,24,48,109,145,175,181), with B=61. Separately, without a cap on B other than H<=181, the search leaves exactly five placements up to reflection:
```
 B     H    ordered sites
61   181    0,6,24,48,109,145,175,181
73   181    0,6,18,36,109,133,175,181
83   173    0,6,12,18,101,125,155,173
89   173    0,12,24,30,119,125,167,173
95   179    0,12,18,24,119,155,173,179
```
Nothing beyond H=181 can improve the first point, and the five-site-list census leaves only one more nondominated pair. The two span-173 placements even use the same eight labels (89,101,107,113,137,149,167,173), but move the largest adjacent gap by six half-slots. The optimization must retain positions rather than just the palette.

These are unconditional restrictions on actual consecutive primes. Both frontier points would occur infinitely often under Dickson, by doubling the offsets and assigning a private prime larger than the whole offset span to every undesired intervening offset, as in the [six-site conditional reduction](https://github.com/eliottcassidy2000/math/blob/e2f3510a1bcda2c56539a6a2f2d1cb11627795ed/research/littlewood-gilbreath-induced-six-cycle-sharp-gap-cap.md). The wheel-admissible desired sites stay admissible on the resulting CRT progression. No unconditional occurrence is claimed. A separate actual-prime check through 20 million found no induced rainbow eight-cycle at *any* gap cap, independently of the conditional statement.

The comparison keeps the atlas [named junctions versus seam prices](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/tight-junction-skeleton-and-seam-prices.md), [component versus local degree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md), and [independent residue checks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) separate. The exact cycle front does not put a guard into the fold-40 tape or prove a general bound on parity runs.

## Reproducible exact replay

The code below directly scans both bounded searches; it independently matches a separate inner-degree-pruned scan.

```js

function direct(C,Hmax){
 const z=new Uint8Array(Hmax+1);z.fill(1,2);
 for(let p=2;p*p<=Hmax;p++)if(z[p])for(let q=p*p;q<=Hmax;q+=p)z[q]=0;
 let sides=[],out=[];
 for(let a=6;a<=C;a+=6)for(let b=6;b<=C&&a+b+24<=Hmax;b+=6)
 for(let c=6;c<=C&&a+b+c+19<=Hmax;c+=6)sides.push([0,a,a+b,a+b+c]);
 sides.sort((a,b)=>a[3]-b[3]);
 const deg=new Uint8Array(8),E=new Uint8Array(8);
 for(let g=1;g<=Math.min(C,Hmax-36);g+=2)if(g%3)
 for(let i=0;i<sides.length;i++)for(let j=i;j<sides.length;j++){
  const A=sides[i],B=sides[j],H=g+A[3]+B[3];if(H>Hmax)break;
  deg.fill(0);E.fill(0);let n=0;
  scan:for(let u=0;u<4;u++)for(let v=0;v<4;v++){
   const d=g+A[u]+B[v];if(!z[d]||2*d<=H)continue;
   if(++deg[u]>2||++deg[v+4]>2){n=-1;break scan;}
   ++n;E[u]|=1<<(v+4);E[v+4]|=1<<u;
  }
  if(n!==8)continue;
  let seen=1;for(let i=0;i<7;i++)for(let u=0;u<8;u++)if(seen>>u&1)seen|=E[u];
  if(seen!==255)continue;
  let S=new Set();for(let u=0;u<4;u++)for(let v=0;v<4;v++)if(E[u]>>(v+4)&1)S.add(g+A[u]+B[v]);
  if(S.size!==8)continue;
  const V=[...A.slice().reverse().map(a=>A[3]-a),...B.map(b=>A[3]+g+b)];
  if([3,5,7].some(p=>new Set(V.map(a=>a%p)).size===p))continue;
  out.push(V);
 }
 return out;
}
const expected=[[[0,6,24,48,109,145,175,181]],[[0,6,24,48,109,145,175,181],[0,6,18,36,109,133,175,181],[0,6,12,18,101,125,155,173],[0,12,24,30,119,125,167,173],[0,12,18,24,119,155,173,179]]];
const found=[direct(61,427),direct(181,181)];
if(JSON.stringify(found)!==JSON.stringify(expected))throw Error('frontier');
console.log(found);
```

For the separate check on actual consecutive primes:

```js

function actual(N,k=4){
 const c=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!c[p])for(let j=p*p;j<=N;j+=p)c[j]=1;
 const P=[];for(let p=3;p<=N;p+=2)if(!c[p])P.push(p);
 let count=0, rainbow=0, cycle=[], best=0;
 for(let i=1;i+2*k-1<P.length;i++){
  let H=(P[i+2*k-1]-P[i])/2,j=0;
  if(P[i+k-1]-P[i]>=H||P[i+k]-P[i]<=H)continue;
  for(;j+1<2*k;j++)if(j!==k-1&&(P[i+j+1]-P[i+j])%12)break;
  if(j!==2*k-1)continue;
  ++count;
  const deg=new Uint8Array(2*k),E=Array.from({length:k},()=>[]),lens=new Set();
  for(let a=0;a<k;a++)for(let b=k;b<2*k;b++){
   const d=(P[i+b]-P[i+a])/2;if(2*d>H&&d>=2&&!c[d]){deg[a]++;deg[b]++;E[a].push(b);lens.add(d);}
  }
  best=Math.max(best,lens.size);
  if(deg.some(x=>x!==2)||lens.size!==2*k)continue;
  ++rainbow;
  const seen=new Set([0]),fr=[0];while(fr.length)for(let b of E[fr.pop()])for(let v=0;v<k;v++)if(E[v].includes(b)&&!seen.has(v)){seen.add(v);fr.push(v)}
  if(seen.size===k)cycle.push(P.slice(i,i+2*k));
 }
 return {N,k,all:P.length-2*k+1,count,best,rainbow,cycle};
}
const p=actual(20000000,4);
if(p.all!==1270599||p.count!==6||p.best!==4||p.cycle.length)throw Error('prime census');
console.log(p);
```
