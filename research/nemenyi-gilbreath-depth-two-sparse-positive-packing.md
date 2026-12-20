# Positive multiples of three can pack into a divisible run separated by zeros

For consecutive prime half-gaps $g_i$, write $d_i=|g_{i+1}-g_i|$ and $D_i=|d_{i+1}-d_i|$. Take a depth-two interval where every $D_i$ is divisible by three, including zero, then charge one only at the positive $D_i$. This is **neither** [the longest divisible run](https://github.com/eliottcassidy2000/math/blob/5a85ff4509eda45e2290e90a6802063b3203d6e3/research/nemenyi-gilbreath-depth-two-divisibility-wheel-and-actual-attainments.md) **nor** [the longest contiguous positive run](https://github.com/eliottcassidy2000/abstract-structures/blob/26d5cb9c8d00ae99f14fefa086e079f09f9086c6/abstract-concepts/gilbreath-positive-depth-two-mod-three-wheel.md).

| Half-gap cap | Exact admissible score for residues $d_i\bmod3=0,1,2$ | Observed through 20M, starts above 220 |
|---:|---|---|
| 4 | 0, 0, 0 | 0, 0, 0 |
| 5 | 0, 8, 0 | 0, 3, 0 |
| 6 | 8, 9, 1 | 3, 5, 1 |

The exact admissible scores are unconditional upper bounds on actual consecutive-prime blocks starting above 220. For cap five the score-three actual window is 10301–10337, exceeding the longest contiguous positive run of two. At cap six the residue-one score-five window is 2352619–2352689. The cap-six residue-two maximum of one is attained at 653–673. No attainment of the admissible maxima eight or nine is asserted.

The wheel state now keeps the last half-gap and the **whole** previous first difference, not just its residue. Fix a residue $r$. A move is allowed when the new first difference is congruent to $r$, and it scores one when it is different from the previous first difference. Thus a zero move keeps the old difference and may serve as a spacer between positive cells. On each finite prime-wheel component, dynamic programming maximizes a sum of these move scores. If an optimal tape covers all residue classes at a larger prime, branch over deleting a complete residue class from the full component and solve again. The branch pruning uses the maximal possible score, not the length of the longest tape. The initial wheel uses primes through 19 and all components here have at most 214 sites. The witness need only be checked against primes up to its number of sites. That is why a passing tape is genuinely all-prime-admissible, though it may not occur among consecutive primes.

## Replay
```js
const P=[3,5,7,11,13,17,19],W=P.reduce((a,b)=>a*b,1),C=new Uint8Array(W);for(const p of P)for(let x=0;x<W;x+=p)C[x]=1;
const U=[];for(let i=0;i<W;i++)if(!C[i])U.push(i);
function pieces(A,h){let out=[],L=[];for(const v of A){if(L.length&&v-L.at(-1)>h){out.push(L);L=[]}L.push(v)}if(L.length)out.push(L);return out;}
function runs(h){const a=U.findIndex((x,i)=>i>0&&x-U[i-1]>h);if(a<0)throw Error("no cut");
 const seq=U.slice(a).concat(U.slice(0,a).map(x=>x+W)), blocks=new Map;
 for(const L of pieces(seq,h)){const a=L.map(x=>x-L[0]),b=L.map((_,i)=>L.at(-1)-L.at(-1-i)),f=a.join(),g=b.join();
 blocks.set(f<g?f:g,f<g?a:b);}
 return [...blocks.values()].sort((a,b)=>b.length-a.length);}
function best(A,h,r){
 let M=A.map(()=>new Map),win=[0,[]];
 function go(i,last,d){
  let key=100*last+d+1;if(M[i].has(key))return M[i].get(key);
  let b=[0,[A[i]]];
  for(let j=i+1;j<A.length&&A[j]-A[i]<=h;j++){
   let g=A[j]-A[i],p=last?Math.abs(g-last):-1;if(p>=0&&p%3!==r)continue;
   let c=go(j,g,p), z=c[0]+(d>=0&&p!==d?1:0);
   if(z>b[0]||z===b[0]&&c[1].length+1<b[1].length)b=[z,[A[i],...c[1]]];
  }
  M[i].set(key,b);return b;
 }
 for(let i=0;i<A.length;i++){let w=go(i,0,-1);if(w[0]>win[0]||w[0]===win[0]&&w[1].length<win[1].length)win=w;}
 return win;
}
function test(h,r){
 const candidates=runs(h);if(candidates[0].length>214)throw Error("cap");let win=0,sites=[];
 const more=[]; for(let p=23;p<=candidates[0].length;p+=2)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d))more.push(p);
 function search(A){const [z,v]=best(A,h,r);if(z<=win)return;
  for(const p of more){if(p>v.length)break;if(new Set(v.map(x=>x%p)).size<p)continue;
   for(let c=0;c<p;c++)for(const B of pieces(A.filter(x=>x%p!==c),h))if(B.length>win+2)search(B);
   return;
  }
  win=z;sites=v;
 }
 for(const A of candidates)if(A.length>win+2)search(A);
 const gaps=sites.slice(1).map((x,i)=>x-sites[i]),d=gaps.slice(1).map((x,i)=>Math.abs(x-gaps[i]));
 if(d.some(x=>x%3!==r)||d.slice(1).filter((x,i)=>x!==d[i]).length!==win||[...P,...more].some(p=>new Set(sites.map(x=>x%p)).size===p))throw Error("witness");
 return {h,r,win,gaps};
}
const report=[4,5,6].flatMap(h=>[0,1,2].map(r=>test(h,r)));
if(report.map(x=>x.win).join()!=="0,0,0,0,8,0,8,9,1")throw Error("wheel score");
```

For the actual prime scan, maintain the cumulative number of positive entries since the last failed divisibility or cap test.
```js
const data=(()=>{
const N=20000000, S=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!S[p])for(let x=p*p;x<=N;x+=p)S[x]=1;
let last=0,g=-1,d=-1,ix=0;
const R=Array.from({length:3},()=>Array.from({length:3},()=>[0,0,0,0,0]));
const ring=new Uint32Array(4096);
for(let p=3;p<=N;p+=2)if(!S[p]){
 const h=(p-last)/2,dd=Math.abs(h-g),z=Math.abs(dd-d);
 ring[ix&4095]=p;
 for(let cap=4;cap<=6;cap++)for(let k=0;k<3;k++){
   const a=R[cap-4][k];
   if(ix>=3&&ring[(ix-3)&4095]>220&&h<=cap&&g<=cap&&ring[(ix-2)&4095]-ring[(ix-3)&4095]<=2*cap&&z%3===0&&dd%3===k){
     if(!a[4])a[4]=ring[(ix-3)&4095];a[0]+=+(z!==0);if(a[0]>a[1]){a[1]=a[0];a[2]=a[4];a[3]=p;}
   }else a[0]=a[4]=0;
 }
 last=p;g=h;d=dd;ix++;
}
return R.map(row=>row.map(a=>a.slice(1,4)));
})();
if(JSON.stringify(data)!=="[[[0,0,0],[0,0,0],[0,0,0]],[[0,0,0],[3,10301,10337],[0,0,0]],[[3,128431,128473],[5,2352619,2352689],[1,653,673]]]")throw Error("actual score");
```
