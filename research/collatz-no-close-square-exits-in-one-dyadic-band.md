# Ordinary square-sum exits within 256 odd steps must change dyadic bands

Take an actual segment of the ordinary accelerated +1 orbit, from the source of a marked square-sum edge through the target of a second mark. Suppose the two sources are g odd steps apart and the two sources have odd predecessors. If 1≤g≤256, the full segment cannot be contained in a single [M,2M), for M≥2^64. In particular for any nontrivial candidate cycle on the [stated small-start input](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), nearby square marks certify an actual band crossing. The assumption concerns the whole marked segment, including the second mark's outgoing step.

This joins the [four-step square edge test](https://github.com/eliottcassidy2000/math/blob/9fd6a463704c6ca5050323c1bc6f3900e6352133/research/collatz-ordinary-square-exit-separation-and-cycle-budget.md) to the [exact +1 compiler horizon](https://github.com/eliottcassidy2000/math/blob/901c38558d49132d1f6a55f6e5bc182192475498/research/collatz-marked-bands-six-billion-step-farey-horizon.md), instead of charging generic expensive marks regardless of their height.

There are no gaps 1,2,3 by the square-edge test. In a single band all valuations are 1 or 2, so both marked exponents must equal 2. Because the second mark's source is 2 mod 3, its immediately preceding halving exponent is odd, hence 1. The exact +1 compiler gives all same-band mechanical words through length g+1. The code uses their forward initial phase instead of terminal phase: the ideal fractional angle under the map adds log₂3 at each step, so either coordinate labels the same rotation cells. Ordering the cuts compares 2^ceil(i log₂3)/3^i by integer cross products. Crossing a cut increments the corresponding partial halving sum by one.

For each of the **8,044** mechanical words retained by the three exponent tests, compute the two-root equation in the dyadic and ternary coordinates. One of mod 256 (even roots) or mod 243 (both roots divisible by 3 because their marked sources have odd predecessors) rejects it. The result is exact for this finite window; there is no arithmetic claim for g>256.

If a marked cycle has a fixed dyadic base, intervals from a marked source to the *next* marked source partition its steps, whereas the tests above extend each interval by one edge. Consequently any actual band-crossing edge can witness at most **two** tested intervals (the only overlap is a following marked edge). Thus twice the total band-crossing count bounds the number of consecutive-mark spacings at most 256. This is a usable bridge to the [existing multi-band population and crossings work](https://github.com/eliottcassidy2000/math/blob/77620f366456995418f293ae616bf219ba478200/research/collatz-one-cut-dyadic-itinerary-population-budget.md), not a new lower bound on the number of marks.

```js
    function pw(e,m){let x=1;while(e-->0)x=2*x%m;return x;}
    function comp(n,k){if(!k)return n===0?[[]]:[];const z=[];
      for(let x=1;x<=n-k+1;x++)for(const q of comp(n-x,k-1))z.push([x,...q]);
      return z;}
    function local(a,w,c,m,step){
      const A=pw(a,m),C=pw(c,m);let J=0,Q=1,P=1;
      for(const b of w){J=(3*J+Q)%m;Q=Q*pw(b,m)%m;P=3*P%m;}
      const K=((P+J*(A+3))*(C+3)+Q*(A+3))%m;
      const V=Q*(A+3)*C%m,W=3*P*(C+3)%m;
      const S=new Set();
      for(let u=0;u<m;u+=step)S.add(V*u*u%m);
      for(let t=0;t<m;t+=step)if(S.has((K+W*t*t)%m))return true;
      return false;
    }
function bandCheck(g){
 const n=g+1, h=Array.from({length:n+1},(_,i)=>(3n**BigInt(i)).toString(2).length-1);
 const cuts=Array.from({length:n},(_,j)=>{const i=j+1;return [i, (1n<<BigInt(h[i]+1)),3n**BigInt(i)];});
 cuts.sort(([,a,b],[,c,d])=>a*d<b*c?-1:a*d>b*c?1:0);
 let tested=0, surviving=0;
 for(let j=-1;j<cuts.length;j++){
   if(j>=0)h[cuts[j][0]]++;
   const w=h.slice(1).map((y,i)=>y-h[i]);
   if(w[0]!==2||w[g]!==2||w[g-1]!==1)continue;
   tested++;
   if(local(2,w.slice(1,g),2,256,2)&&local(2,w.slice(1,g),2,243,3))surviving++;
 }
 return [tested,surviving];
}
let count=0;
for(let g=4;g<=256;g++){
  const [n,left]=bandCheck(g);count+=n;
  if(left)throw Error(g);
}
if(count!==8044)throw Error(count);
```
