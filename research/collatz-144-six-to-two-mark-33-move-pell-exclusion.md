# From the six-halving mark to the 144 aliquot rail: 33 moves excluded

Combine the [exact six-halving predecessor at the fifth-split minimum](./collatz-fifth-split-exact-square-mark-six-halvings-eight-rails.md) with the [two-halving 144 Pell rail](./collatz-144-1440-sharp-two-halving-square-mark-pell-seams.md). Conditional on the former marked minimum in the t=0 mod 8 chart, no source of the latter kind can be reached within 33 ordinary moves from the minimum without dropping below it. This is a mixed-mark exclusion, not a cycle exclusion.

Let m=(48u²+1)/67, u divisible by 3, u²≡35369 mod 67, with m≡25339 mod 65536 and m≥242049787. The possible two-halving source is y=(144v²−1)/7 with v≡±3 mod 7 and y≡41 mod 16. An accelerated word gives By=Am+C. Starting with a=1, enumerate ordinary costs through 33, pruning incompatible odd prefixes using the known dyadic address and any prefix with decreasing affine slope already below m at the smallest possible mark. Test both square families in each listed residue ring. Just one word survives:

    (1,2,1,2,1,1,2,2,1,1,1,2,3)
    B=1048576, A=1594323, C=3738143.

The marked endpoint equation reduces exactly to X²−469Y²=−89182135 with X=5103u, Y=1024v. Multiplication by 137215+6336√469 has norm one and preserves X modulo 9 on integral solutions. To exhaust representatives, allow sign change and scale the positive embedding by powers of this unit so it lies between √(|N|/ε) and √(|N|ε). The conjugate embedding is negative, so Y≥0 and Y≤√|N|(√ε+1/√ε)/(2√469)<120000. The only representatives in that box are (±2139459,98792); X is ±3 mod 9, whereas X=5103u is 0 mod 9. The Pell obstruction is global in the sense that it uses the list of integral norm orbits, even though its final read is modulo 9.

```js

const mod=(a,m)=>(a%m+m)%m;
const ranges=[5,7,9,11,13,17,19,23,25,29,31,37,41,49,59,67,81,125,343];
const tests=ranges.map(m=>{
 const S=new Set(),T=new Set();
 for(let u=0;u<67*m;u++){
  if(u%3===0||m%3!==0){
    if((u*u-35369)%67===0)S.add(mod((48*u*u+1)/67,m));
  }
 }
 for(let v=0;v<7*m;v++)if([3,4].includes(v%7))T.add(mod((144*v*v-1)/7,m));
 return [m,[...S], [...T]];
});
function run(cap){
 const counts={}, rows={}; 
 function dfs(w,B,A,C,K){
   if(w.length){
 if(A*242049787+C < B*242049787 && A<B)return;
    const g=Math.min(65536,16*B);
    let alive=mod(A*25339+C-B*41,g)===0;
    for (const [m,S,T] of tests) {
      const Y=new Set(T.map(y=>B*y%m));
      if(!S.some(x=>Y.has(mod(A*x+C,m)))){alive=false;break}
    }
    if(alive){const r={w,K,B,A,C}; (rows[K]??=[]).push(r);}
   }
   for (let a=1; a+1+K<=cap; a++) {
    if(w.length===0 && a!==1)continue;
    // Allow arbitrary terminal tests to fail; prune only incompatible known m dyadic trajectory on extension.
    const b=B*2**a, aa=A*3, cc=3*C+B;
    if(mod(aa*25339+cc-b,Math.min(65536,2*b)))continue;
    dfs([...w,a],b,aa,cc,K+a+1);
   }
 }
 dfs([],1,1,0,0);return rows;
}

const R=run(33);
if(JSON.stringify(Object.keys(R))!=="[\"33\"]" ||
   R[33].length!==1 ||
   R[33][0].w.join()!=="1,2,1,2,1,1,2,2,1,1,1,2,3")
  throw Error("word sieve");
const small=[];
for(let y=0;y<=120000;y++){
 const d=469*y*y-89182135;
 if(d<0)continue;
 const x=Math.round(Math.sqrt(d));
 if(x*x===d)small.push([x,y]);
}
if(JSON.stringify(small)!=="[[2139459,98792]]" ||
  2139459%9!==6 || 137215%9!==1 || 6336%9!==0 ||
  137215**2-469*6336**2!==1) throw Error("Pell representatives");
```
