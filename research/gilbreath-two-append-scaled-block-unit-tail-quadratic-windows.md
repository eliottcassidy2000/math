# Quadratic windows for two-append Gilbreath renewal

The [first-core-entry algorithm](https://github.com/eliottcassidy2000/math/blob/bb04239445e1bb2501d648e3ac984834970fa3e2/research/gilbreath-two-append-first-core-entry-arbitrary-gap-filter.md) scans gap labels in linear time in the maximum driver. In a different regime one can represent **every** successful first gap without scanning the labels. Assume the old edge consists of (n) multiples of (M), followed by (r≥1) copies of 1. In a first-gap interval [1,U], it takes

    O((1+U/M) n (1+log(M+1)+log(n+1)))

arithmetic operations (replace n by n+1 for the empty block), independent of r except for the arithmetic on it and the requested ceiling U. Output: parity intervals, directly usable for CRT gap filters. This is useful when U/M and n are small but M is huge. This is an exact statement for compressed integer edges, not a claim that actual prime edges have this form.

## Derivation

The first append makes a new edge y₀=x, yᵢ₊₁=|yᵢ−aᵢ|. To accept all positive second gaps up to its ceiling, it suffices and is necessary that yᵢ≤cᵢ+Σ_(j>i)yⱼ at every site, where c₀=2 and other cᵢ=1; use c₀=1 to require the second gap zero too. This is the renewal criterion from the linked note.

1. On every real grid cell [Mq,M(q+1)], the yᵢ up to (and including) the value entering the unit tail are affine with slopes ±1. The endpoints are multiples of M separated by M. An M-multiple driver cannot put a kink strictly inside this grid segment. The two endpoint folds therefore contain the entire path information for the cell, not just endpoint renewal.
2. Let z=yₙ be the value entering the r unit drivers. Their total orbit mass including z and the final value is
       
       Tᵣ(z)=(r+1)z−r(r+1)/2                    if z≥r,
       Tᵣ(z)=z(z+1)/2+floor((r−z+1)/2)      if 0≤z≤r.

   The formulas agree at r. Every unit-tail gate before the last is safe, since descent is at most one. The last is safe iff z≤r+1. Clip each cell to this bound.
3. Fix input parity. The entering z is affine and moves by ±2 per lattice step; the floor term in Tᵣ is then affine on the low side. On each parity, Tᵣ has nondecreasing two-step differences: below r this follows from the quadratic, above r the slope is 2(r+1), and a crossing increment is bounded by that slope and is at least the last entirely-low increment. Each scaled gate's **surplus** is Tᵣ(z) plus an affine function of x on that parity cell. It is discrete convex even if the z-order is reversed. Its strictly negative sublevel set is a single integer interval. Find its minimum and two endpoints by binary search; use affine suffix totals at cell endpoints to evaluate a gate in constant arithmetic. Union the bad intervals and complement them in the clipped cell. There are at most n+1 good intervals per parity per cell. Sorting them costs O(n log(n+1)). The first permitted x in an output parity interval under a congruence follows by CRT, without a search in x.

## Large exact case

Take scaled drivers (40,000,000; 20,000,000; 10,000,000) followed by 40,000,000 unit drivers. The old edge has no hole. Among the 110,000,001 positive first-gap labels through its ceiling, precisely these two inclusive intervals veto positive renewal:

    49,995,529 through 50,004,473
    69,995,527 through 70,004,471.

In particular, this is not an interval-monotone failure in the original gap. It is an exact hole calculation for the synthetic edge, not evidence of a prime failure. Fold signs here play the same role as the retained information in the [first-hit shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/65f0d4e690c5636a3d81344344c100712fecc94b/abstract-concepts/first-hit-shadow-and-microscopic-read-floor.md): endpoint data are sufficient within a cell only after proving that no hidden fold can intervene.

## Replay

The reference uses numbers at the displayed scales; use exact integer arithmetic for larger parameters. The small census compares against full expansion, testing 635,976 first-gap labels.

```js
function windows(a,M,r,U,positive=true){
 if(a.some(x=>x%M)||r<1)throw Error('input');
 const n=a.length, out=[];
 // y followed by r one-drivers, counting both ends exactly once.
 function tail(y){
   if(y>=r)return (r+1)*y-r*(r+1)/2;
   return y*(y+1)/2+Math.floor((r-y+1)/2);
 }
 for(let b=0;b<=U;b+=M)for(let p=0;p<2;p++){
   const lo=Math.max(1,b),hi=Math.min(U,b+M-1);
   const first=lo+((p-lo%2+2)%2); if(first>hi)continue;
   const N=Math.floor((hi-first)/2);
   let L=0,R=N;
   let A=[b],B=[b+M];for(const d of a){A.push(Math.abs(A.at(-1)-d));B.push(Math.abs(B.at(-1)-d));}
   const z=(i,t)=>A[i]+(B[i]-A[i])*(first+2*t-b)/M;
   if(z(n,0)>r+1&&z(n,N)>r+1)continue;
   if(z(n,0)>r+1)L=Math.ceil((z(n,0)-r-1)/2);
   if(z(n,N)>r+1)R=N-Math.ceil((z(n,N)-r-1)/2);
   if(L<=R){
    const holes=[];
    const sA=[...A],sB=[...B]; for(let j=n-2;j>=0;j--){sA[j]+=sA[j+1];sB[j]+=sB[j+1];}
    for(let i=0;i<n;i++){
      const f=t=>{let h=first+2*t-b;
        let v=i+1<n?sA[i+1]+(sB[i+1]-sA[i+1])*h/M:0;
        return tail(z(n,t))+v-z(i,t)+1+Number(positive&&i===0);};
      let l=L,h=R;while(l<h){let m=Math.floor((l+h)/2);if(f(m)<=f(m+1))h=m;else l=m+1;}
      const q=l;if(f(q)>=0)continue;
      l=L;h=q;while(l<h){let m=Math.floor((l+h)/2);if(f(m)<0)h=m;else l=m+1;}const left=l;
      l=q;h=R;while(l<h){let m=Math.ceil((l+h)/2);if(f(m)<0)l=m;else h=m-1;}
      holes.push([left,l]);
    }
    // Also emit the terminal-failure regions.
    let start=0;
    for(const [l,h] of [[0,L-1],...holes.sort((u,v)=>u[0]-v[0]),[R+1,N]]){
       if(l>h)continue;
       if(l>start)out.push([first+2*start,first+2*(l-1)]);
       start=Math.max(start,h+1);
    }
    if(start<=N)out.push([first+2*start,first+2*N]);
   }
 }
 return out;
}
function brute(a,r,x,positive){const w=[x];for(const d of [...a,...Array(r).fill(1)])w.push(Math.abs(w.at(-1)-d));let S=1;for(let i=w.length-1;i>=0;i--){if(w[i]>S+Number(positive&&i===0))return false; S+=w[i];}return true;}
let count=0;
function ck(a,M,r,U,p){const v=windows(a,M,r,U,p);let s=new Set;for(const [l,h] of v)for(let x=l;x<=h;x+=2){if(s.has(x))throw Error('overlap');s.add(x);}
for(let x=1;x<=U;x++){if(s.has(x)!==brute(a,r,x,p))throw Error(JSON.stringify([a,M,r,U,p,x,v]));count++;}}
for(let M=1;M<=8;M++)for(let n=0;n<=4;n++)for(let j=0;j<3**n;j++)
 for(let r=1;r<=9;r++)for(let p of [false,true])ck(Array.from({length:n},(_,i)=>M*Math.floor(j/3**i)% (3*M)),M,r,r+7*M,p);
let big=windows([40000000,20000000,10000000],10000000,40000000,110000001,true);
const near=[49995528,49995529,50004473,50004474,69995526,69995527,70004471,70004472,110000001];
if(near.map(x=>big.some(([l,h])=>l<=x&&x<=h&&(x-l)%2===0)).join()!=="true,false,false,true,true,false,false,true,true")throw Error("large case");
console.log({count,big});
```
