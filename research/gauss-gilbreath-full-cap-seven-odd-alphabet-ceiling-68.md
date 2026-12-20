# Full cap-seven odd half-gap alphabet: sharp admissible ceiling 68

[The three-letter study](https://github.com/eliottcassidy2000/math/blob/a657b8a52f945c9415bb6aa21e4b6c58aabb5dff/research/weil-gilbreath-cap-seven-three-alphabet-odd-gap-ceilings.md) left all four full gap sizes {2,6,10,14} open. The sharp **admissible** maximum for the full alphabet is **68 gaps**, with **3,904 distinct extremal gap words**. Thus no actual consecutive-prime run has 69 gaps in this alphabet. For actual starts through 50 million, the maximum is **14**, uniquely attained from **4201 to 4289**. This is a bounded-gap result, not a proof of the prime-2 wall.

## One wheel for all missing-residue choices

Write an odd position as 2j+1 and use steps 1,3,5,7. For each odd prime through 23, admissibility says the marked indices miss at least one class. A single translation of all indices, chosen by CRT, moves all the missed classes simultaneously to the natural excluded value (p−1)/2. Thus it suffices to test paths in one periodically sieved index line, not to branch over missing classes.

Put M=3·5·7·11·13·17·19=4,849,845. Indices 1 through 7 are all blocked on this base wheel (they represent 3,5,7,9,11,13,15). No path crosses any translate of those seven consecutive blocked indices since its step is at most seven. The line therefore splits into identical base windows starting at 8 mod M. Add prime 23 by scanning just the 23 lift phases of this window. At an allowed index, take one plus the largest predecessor length among the four steps, or zero if there is no allowed predecessor. The maximum is 68. This is an exhaustive certificate even for arbitrarily far-out starts.

Trace back the maxima, using only predecessor lengths one smaller. There are 4,864 named wheel paths of length 68. Of these 768 first fail the extra wheel at 29, and 192 first fail at 31. No other prime rejects any of the remaining paths: test through 83, and above that a word of 69 marks cannot fill a wheel. The 3,904 remaining paths give 3,904 distinct gap words. A witness in half-gaps starts with a six step in full-gap units:
    
    3,5,3,7,5,1,5,7,5,3,1,5,3,7,3,3,5,7,5,3,7,5,7,3,5,7,3,5,7,5,3,3,7,3,5,3,1,5,1,5,7,5,7,5,3,1,5,7,5,7,3,3,5,1,5,3,3,3,1,5,1,5,7,3,5,3,7,3

For prime starts at or below 23, it is enough to check through 23+69·14, because any violating run has a violating 69-step prefix in that interval. The largest run starting this low has three gaps. The fact that the upper bound is attained by admissible words does not show that any of them occur on actual consecutive primes.

## Exact replay (JavaScript)

```js
const wheel=(()=>{
const P=[3,5,7,11,13,17,19],M=P.reduce((a,b)=>a*b,1),gaps=[1,3,5,7],A=new Uint8Array(M).fill(1);
for(const p of P)for(let j=(p-1)/2;j<M;j+=p)A[j]=0;
let cut=-1;for(let j=0;j<M;j++)if([0,1,2,3,4,5,6].every(i=>!A[(j+i)%M])){cut=(j+7)%M;break;}
const D=new Int16Array(M),Q=[29,31,37,41,43,47,53,59,61,67,71,73,79,83],full=Q.map(p=>(1n<<BigInt(p))-1n);
let mx=0,all=[],W=new Set, fail={},tries=0;
for(let r=0;r<23;r++){
 D.fill(-1);let E=[],max=0;
 for(let i=0,j=cut,q=(cut+r*M)%23;i<M;i++){
  if(A[j]&&q!==11){
   let b=0;for(const h of gaps)if(i>=h&&D[i-h]>=0)b=Math.max(b,1+D[i-h]);D[i]=b;
   if(b>max){max=b;E=[];}if(b===max)E.push(i);
  }
  if(++j===M)j=0;if(++q===23)q=0;
 }
 if(max>mx)mx=max;
 all.push({r,max,E:E.length});
 if(max===68){function bt(i,t){
   if(!D[i]){tries++;const word=[...t].reverse(), mask=Q.map(()=>1n);let x=0;for(const h of word){x+=h;Q.forEach((p,j)=>mask[j]|=1n<<BigInt(x%p));}
    const z=mask.findIndex((b,j)=>b===full[j]);if(z<0)W.add(word.join(","));else fail[Q[z]]=(fail[Q[z]]||0)+1;return;}
   for(const h of gaps)if(i>=h&&D[i-h]===D[i]-1){t.push(h);bt(i-h,t);t.pop();}
 }for(const i of E)bt(i,[]);}

}
return {M,cut,mx,all,W:W.size,first:[...W][0],fail,tries};
})();
const phase=wheel.all.map(x=>x.max).join(",");
if(wheel.cut!==8||wheel.mx!==68||wheel.W!==3904||wheel.tries!==4864||wheel.fail[29]!==768||wheel.fail[31]!==192||phase!=="63,66,63,68,61,67,63,65,68,63,67,60,67,63,68,65,63,67,61,68,63,66,63")throw Error("wheel");
const actual=(()=>{
const N=50000000,B=N+1000,C=new Uint8Array(B+1),G=new Set([2,6,10,14]);for(let p=2;p*p<=B;p++)if(!C[p])for(let i=p*p;i<=B;i+=p)C[i]=1;
let a=3,s=3,l=0,top=0,small=0,H=[];
for(let p=5;p<=B;p+=2)if(!C[p]){if(G.has(p-a)){if(!l)s=a;l++;if(s<=23)small=Math.max(small,l);if(s<=N){if(l>top){top=l;H=[];}if(l===top)H.push([s,p]);}}else l=0;a=p;}return {top,small,H};
})();
if(JSON.stringify(actual)!=='{"top":14,"small":3,"H":[[4201,4289]]}')throw Error("actual");
```
