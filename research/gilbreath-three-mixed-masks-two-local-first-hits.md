# A legal third mixed-mask block with two exact first hits

The [two-block mixed-mask construction](https://github.com/eliottcassidy2000/math/blob/20881af7cd8963630150a9b01d18cf24f0ce8e5d/research/gilbreath-mixed-pascal-mask-common-first-hit-admissible.md) leaves room for a third block. For the ordered source letters 1,5,t with t free, impose a common left mark, positive even filler C and scale K, and 3 not dividing C. Require **two** local first hits: starting at block 1 or block 2, the first left read strictly exceeding its own starting gap must come at depth b. Require all 3b+1 offsets of the joined tape to be admissible on every wheel with a common origin.

| Block width b | least largest gap | sole (C,K,t) |
|---:|---:|:---|
| 8 | 770 | (10,40,19) |
| 16 | 1151150 | (110110,80080,13) |
| 32 | 404616101890 | (73025732780,25506951470,13) |

All three minimizers have alternating, full, alternating masks. At width 8 the physical tape is four (50,10) pairs, eight 210s, and four (770,10) pairs. The two first-hit values are 160 and 560, both at local depth 8. A common start for primes up to 25 is 171266351. At width 16 the two first-hit values are 320320 and 640640, both at local depth 16. At width 32 the local hits are 102027805880 and 204055611760, with common small-wheel start 1224161385871253283549446960220942331. This is a second *local* read anchored at the middle block, not a claim about the original left trace at depth 2b. It is also not a consecutive-prime realization.

## Why the short finite search is exhaustive

Modulo 3, a unit filler permits only a full block with marked step zero or an alternating block with marked step minus the filler. The letters 1,5 force K=C modulo 3, hence 1 is alternating and 5 is full. The common left mark is zero, so an alternating block starts with its marked gap. The third letter is alternating when t=1 modulo 3 and full when t=2 modulo 3. A third distinct mask geometry is impossible in this unit-filler model. Every admissible block has zero return mod 3 and leaves the same choice of origin.

The first block's left reads after its first difference are zero before depth b, and its first difference has size K. The full middle block is constant until the next seam. Inspecting each one-block cone plus the next first mark gives the two values 4K and K|t−5| at depth b. Thus the strict first-hit conditions are C<3K and (t−10)K>C; a smaller or equal positive t cannot pass the second one.

Write F=C+5K for the full middle gap. Every prime p≤b+1 must divide F because that block alone has b+1 addresses in progression. Let P be their product. In the first alternating block the even boundaries have step 2C+K=2F−9K; every prime p≤b/2+1 other than 3 must divide K. Let Q be that product. Thus F ranges over positive multiples of P, K over multiples of Q in the strict interval F/8<K<F/5, and the largest gap H=F+(t−5)K satisfies H>2F. If the last mask is full its gap H is also a multiple of P. These tests leave a bounded arithmetic search once a witness is in hand; primes above 3b+1 cannot fill by cardinality.

For b=8, H≤770 forces F=210 and K=40. The only possible last letters are 13,16,19; mod 7 vetoes the first two (mod 11 also vetoes 13). For b=16, H≤1151150 forces F=510510 and t=13, since no full last gap can lie strictly between 2F and the cap, and t≥16 is already too expensive. The K values left by the arithmetic constraints give 140 first vetoes at 11, 13 at 13, one at 19, and exactly the surviving K=80080.

## Replay

```js
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function primes(n){return Array.from({length:n-1},(_,i)=>i+2).filter(prime);}
function blocks(b,C,K,a){return a.flatMap(x=>Array.from({length:b},(_,j)=>C+(x%3===2||j%2===0?K*x:0)));}
function offs(g){let a=[0];for(let x of g)a.push(a.at(-1)+x);return a;}
function opt(b,mmax){
 const P=primes(b+1).reduce((a,b)=>a*b,1),Q=primes(b/2+1).filter(p=>p!==3).reduce((a,b)=>a*b,1);
 const tests=primes(3*b+1).filter(p=>p!==2&&p!==3&&Q%p!==0);
 let best=mmax*P,win=[],examined=0;
 for(let F=P;2*F<best;F+=P){
  for(let K=(Math.floor(F/(8*Q))+1)*Q;5*K<F;K+=Q){
   if(K%3===0)continue;const C=F-5*K;
   for(let t=6+Math.floor(F/K);F+(t-5)*K<=best;t++){
    if(t%3===0||t%3===2&&(F+(t-5)*K)%P!==0)continue;
    examined++;
    const a=offs(blocks(b,C,K,[1,5,t]));
    if(tests.some(p=>new Set(a.map(x=>x%p)).size===p))continue;
    const H=F+(t-5)*K;if(H<best){best=H;win=[];}
    win.push({C,K,t,F,total:a.at(-1),a});
   }
  }
 }
 return [P,Q,best,win,examined];
}
const r=[opt(8,30),opt(16,60),opt(32,20)];
const ans=r.map(z=>[z[2],z[3].map(({C,K,t})=>[C,K,t])]);
if(JSON.stringify(ans)!=="[[770,[[10,40,19]]],[1151150,[[110110,80080,13]]],[404616101890,[[73025732780,25506951470,13]]]]")throw Error(JSON.stringify(ans));
function trace(A){const out=[];while(A.length){out.push(A[0]);A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));}return out;}
for(const [b,C,K,t,u] of [[8,10,40,19,171266351n],[16,110110,80080,13,548798955637662731n],[32,73025732780,25506951470,13,1224161385871253283549446960220942331n]]){
 const G=blocks(b,C,K,[1,5,t]),A=offs(G);
 for(let j=0;j<2;j++){const a=[1,5,t][j],r=trace(G.slice(b*j,b*(j+1)+1));if(r.findIndex(v=>v>C+a*K)!==b||r[b]!==K*([1,5,t][j+1]-a))throw Error("first local hit");}
 for(const p of primes(A.length))if(A.some(x=>(u+BigInt(x))%BigInt(p)===0n))throw Error("CRT");
}
console.log(ans);
```

Archive comparisons: named cycle-return division distinguishes separate returns from a joint lift; apex-shell ranking distinguishes a fixed extra guard from the primary statistic; the Petersen antipodal integer chart distinguishes matching each local sign from requiring one compatible mark. None assumes a prime realization.
