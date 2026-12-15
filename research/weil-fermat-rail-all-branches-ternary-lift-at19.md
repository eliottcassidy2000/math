# An odd-root triangle with all three vertices passing the first test

The [mod-11 mixed rail](https://github.com/eliottcassidy2000/math/blob/7abce1be1ca80467f505edc7b271113bf4dd0610/research/fermat-mixed-signed-rail-odd-root-triangle_20261215.md) leaves one candidate mod 11 and then fails at 11². Here is a stronger local phenomenon at 19, plus an exact finite scope check. The earlier [affine rail cylinders](https://github.com/eliottcassidy2000/math/blob/649f633f9283fd49540fd0e4f53c3d393ae5497d/research/fermat-mixed-signed-table-rails-affine-crt-cylinders.md) give the correct starting guard. The [signed neighbor-orbit test](https://github.com/eliottcassidy2000/math/blob/87e6d96b10ce56dc5f66a103e0948606b2dd8ff8/research/weil-petersen-45-three-row-torsion-and-signed-rails.md) is distinct: it uses prescribed neighbors rather than the three full quadratic sheets.

## A general one-or-three rule

Assume ell≡3 mod 4 and that three phase polynomials over F_ell have distinct simple root pairs ab,bc,ca, with leading coefficients each minus a nonzero square. The product is minus a square, so simultaneous squares can occur only at a,b,c. At each vertex two tests are zero. Take the product of the three *remaining* values, one at each vertex. The three negative leading signs cancel the three signs from grouping the directed differences into unordered pairs, making the product a nonzero square. Therefore an even number of the three remaining values are nonsquares: precisely **one or three** vertices pass mod ell. One cannot lose exactly one or all three at this first level.

At a passing vertex compare the unique lifts of the two incident roots to ell². A square that vanishes modulo ell also vanishes modulo ell², so the shared residue exists at ell² exactly when those two root lifts agree. The third value is a nonzero square and places no further constraint at that layer. This is a necessary-and-sufficient test for the first lift, not a classification at all higher powers.

## An actual Fermat rung with three passing vertices, none lifting

Take M=65536, the seven phase marks `-+--+-+`, and compare phases 0,3,6 under `4h_(i+1)=3h_i+(eps_i−eps_(i+1))/2`. The integer starting cylinder is h₀≡1799 mod 4096; sufficiently large representatives keep all seven offsets positive. The three full tests are f(h_i)=1+2M h_i−h_i².

| Phase | Roots modulo 19 in h₀ | Roots modulo 361 in h₀ |
|---|---|---|
| 0 | 13,16 | 184,206 |
| 3 | 11,16 | 182,301 |
| 6 | 11,13 | 144,279 |

At each of 11,13,16 the remaining value is 9. Hence the joint solution set modulo 19 is exactly all three vertices. All three sets of coinciding roots separate modulo 361, so there is **no** simultaneous solution mod 361. Each of the three pairs separately has a nonzero-square witness at h₀=2,0,9 respectively for phase pairs (0,3),(0,6),(3,6). Those witnesses lift to Z₁₉. The mod-4096 rail guard is compatible with all local tests individually by CRT, so it does not explain the failure.

Write M_r=2^(2^(r−1)). Modulo 361 its successive squaring cycle starts at r=2 and has length 18; for instance its cycle starts 4,16,256,195 and ends at 359 before returning to 4. Thus this exact obstruction persists for every r≡5 mod 18. The earlier mod-11 example similarly persists for r≡3 mod 20, by the squaring cycle modulo 121. The two statements concern different marked words, not an obstruction to all offsets at these rungs.

## Finite shortest-packet comparison

We tested every sign word up to eight phases, and every phase triple, for the first five values M=2,4,16,256,65536 and each Ogg prime at least 5 with distinct split roots. The motif was precisely: three different edges forming a root triangle, each pair having a nonzero-square witness, at least one common mod-ell vertex, and no common mod-ell² lift. Triangle obstructions of this sort require ell≡3 mod4 for the product argument, but the finite test also checks the other primes without relying on that exclusion. Among these tested cases:
- At (11,16) the shortest length is seven, with two (word,triple) receipts including the archived one.
- At (19,65536) the shortest length is seven, with exactly one receipt.
- The other length-seven cases are (11,2) and (11,65536). At 19 there are also length-eight cases with M=2,4,256, and at 31 with M=2,16,65536.
- No case in this specific census occurs with fewer than seven phases. This is a finite statement about this motif and these rungs, not an all-prime bound or an exhaustion of all ways a rail can fail.

The enumeration uses residue checks, not a primality heuristic. A prescribed sign word has exactly one mod-4^(L−1) starting class by the affine CRT cylinder theorem, so no candidate is accidentally excluded by an unsatisfiable integrality guard. Here is the finite replay:

```js
const ps=[5,7,11,13,17,19,23,29,31,41,47,59,71];
const out={};const mod=(a,p)=>(a%p+p)%p;
for(const p of ps){
 const inv=(3*p+1)%4===0?(3*p+1)/4:(p+1)/4;
 const S=new Set(Array.from({length:p},(_,i)=>i*i%p));
 const pp=p*p,inv2=(3*pp+1)%4===0?(3*pp+1)/4:(pp+1)/4;
 const SQ=new Uint8Array(pp);for(let x=0;x<pp;x++)SQ[x*x%pp]=1;
 for(const M of [2,4,16,256,65536]){
  if((M*M+1)%p===0||!S.has((M*M+1)%p))continue;
  const hit=[];
  for(let L=3;L<=8;L++) {
   let count=0,witness;
   for(let b=0;b<(1<<L);b++){
    const E=Array.from({length:L},(_,i)=>b>>i&1?-1:1);
    const A=[],Z=[],V=[];
    for(let i=0;i<L;i++){A.push([]);Z.push([]);V.push([]);}
    const f=x=>mod(1+2*M*x-x*x,p);
    for(let x=0;x<p;x++){let h=x;for(let i=0;i<L;i++){const z=f(h);V[i][x]=z;if(!z)Z[i].push(x);h=mod(inv*(3*h+(E[i]-E[i+1])/2),p);}}
    for(let i=0;i<L-2;i++)for(let j=i+1;j<L-1;j++)for(let k=j+1;k<L;k++){
     if(!Z[i].includes(Z[j][0])&&!Z[i].includes(Z[j][1]))continue;
     if(new Set([...Z[i],...Z[j],...Z[k]]).size!==3 || new Set([Z[i].join(),Z[j].join(),Z[k].join()]).size!==3)continue;
     const I=[i,j,k];if(![[i,j],[i,k],[j,k]].every(([a,b])=>V[a].some((x,t)=>x!==0&&V[b][t]!==0&&S.has(x)&&S.has(V[b][t]))))continue;
     const good=Array.from({length:p},(_,x)=>x).filter(x=>I.every(i=>S.has(V[i][x])));
     if(!good.length)continue;
     let survives=false;
     for(const x of good)for(let y=0;y<p;y++){let h=x+p*y,o=true;for(let i=0;i<=k;i++){if(I.includes(i)&&!SQ[mod(1+2*M*h-h*h,pp)]){o=false;break;}if(i<k)h=mod(inv2*(3*h+(E[i]-E[i+1])/2),pp);}if(o){survives=true;break;}}
     if(survives)continue;
     count++;if(!witness)witness={E,I,Z:I.map(i=>Z[i]),good};
    }
   }
   if(count){hit.push({L,count,witness});break;}
  }
  out[p+","+M]=hit[0]??null;
 }
}
if(out["11,16"].L!==7||out["11,16"].count!==2||out["19,65536"].L!==7||out["19,65536"].count!==1)throw Error("minimal packet");
if(Object.values(out).some(o=>o&&o.L<7))throw Error("short");
console.log(out);
```
The construction does not show a second Fermat orientation, nor make a claim about any actual consecutive-prime gap or Gilbreath run.
