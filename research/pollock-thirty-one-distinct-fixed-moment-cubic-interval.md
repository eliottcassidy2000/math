# Thirty-one distinct tetrahedra suffice for cubic-length fixed-moment intervals

The [15-slot construction with repeats](https://github.com/eliottcassidy2000/math/blob/a4c3fd9c152112257ed02be3d865a452be3e9e1c/research/pollock-fifteen-slot-fixed-moment-cubic-interval.md) uses a half-step between the square and triangular banks. To enforce distinctness, replace each pair by a separated reflection quartet. That makes both moment banks triangular and makes the variable readout even. One four-slot parity selector repairs the lost residue. In contrast with the [growing three-slot angular ladder](https://github.com/eliottcassidy2000/math/blob/66084d4f71fcc883ad01a0ead6b2772b02ec3017/research/littlewood-pollock-growing-angular-three-slot-ladder.md), the total slot count is bounded.

**Theorem.** For every integer R≥1 there is a consecutive interval of length 24R³−20 whose elements are sums of 31 distinct positive tetrahedral numbers, all representations in one fiber of the first and second index moments. Total index is O(R), optimal in order for this interval length. The interval is constructed, not prescribed, and this is not five-term Pollock.

Put F(x)=(x³−x)/6, T(v)=v(v+1)/2, H=300R, B=100R². Use a core triple H+(-2k,-4k,6k), k≥1. Use six quartets, each of the form

    c ± L ± (v+1/2)     (the two signs independent, v≥0 integral).

For j=1,2,3 take (c,L)=(H,40Rj+1/2); for j=4,5,6 take (c,L)=(H+1/2,40Rj). This makes all coordinates integral. The quartet's first moment is fixed; against v=0 its square moment rises by 8T(v) and its F-total rises by 4cT(v), from reflection (odd centered moments vanish). The sums of the three T(v) in the two banks will be b and a respectively. Against k=1 the triple's square moment rises by 56(k²−1); its F-total rises by 28H(k²−1)+24(k³−1). Therefore the common-budget condition is

    7(k²−1)+a+b=B.

At that budget the total changes against the baseline by 4HB+24(k³−1)+2a.

For n=0,…,12R³−1 choose the largest k≤R with 12(k³−1)≤n and set a=n−12(k³−1). If k<R then a<12(3k²+3k+1)≤84R²; if k=R then a≤11. Hence b=B−7(k²−1)−a≥0. Apply [Gauss's three triangular numbers theorem](https://www.math.uni-bielefeld.de/~sieben/Disquisitiones.ocr.pdf#page=175) to a and b. All resulting v+1/2 are less than 15R, since T(v)≤B. The six radial bands, spaced 40R apart, are disjoint even with the half-step center shift, and miss the central triple (whose offsets have magnitude ≤6R). Inside each quartet the two positive and two negative centered offsets are distinct because 0<v+1/2<L. All x≥2. The 27 slots so far give a full even progression of 12R³ points.

For the last four slots add 2H to either list (1,5,9,11) or (2,4,8,12). Both have first moment 26 and second moment 228 before translation; the latter has F-total larger by 21, preserved under the common translation. The selector's entries are all outside the six bands. If U is the bottom of the even progression with the first selector, the two progressions contain every integer from U+20 through U+24R³−1, inclusive. All 31 entries stay O(R). The lower bound on total index follows because a tetrahedral sum is O(S³) at fixed total index S.

## Exact replay

```js
const replay = ()=>{
 let checks=0;const F=x=>(x*x*x-x)/6, T=x=>x*(x+1)/2;
 for(let R=1;R<=9;R++){
 const H=300*R,B=100*R*R;
 const reps=[];for(let x=0;T(x)<=B;x++)for(let y=x;T(x)+T(y)<=B;y++)for(let z=y;T(x)+T(y)+T(z)<=B;z++)reps[T(x)+T(y)+T(z)]??=[x,y,z];
 const core=(k,b,a)=>{
 let arr=[H-2*k,H-4*k,H+6*k];
 for(let j=1;j<=6;j++){const first=j<=3, v=(first?b[j-1]:a[j-4])+0.5,c=H+(first?0:0.5),L=40*R*j+(first?0.5:0);arr.push(c+L+v,c+L-v,c-L+v,c-L-v);}
 return arr;
 };
 const sum=(a,f)=>a.reduce((s,x)=>s+f(x),0);
 const zero=core(1,[0,0,0],[0,0,0]),selectors=[[2,4,8,12],[1,5,9,11]].map(l=>l.map(v=>2*H+v));
 const base=sum(zero,F)+4*H*B+sum(selectors[1],F),S=sum(zero,x=>x)+sum(selectors[1],x=>x),Q=sum(zero,x=>x*x)+8*B+sum(selectors[1],x=>x*x);
 for(let z=20;z<24*R**3;z++){
 const n=(z-(z%2?21:0))/2;
 let k=1;while(k<R&&12*((k+1)**3-1)<=n)k++;
 const a=n-12*(k**3-1),b=B-7*(k*k-1)-a,arr=[...core(k,reps[b],reps[a]),...selectors[z%2?0:1]];
 if(new Set(arr).size!==31||Math.min(...arr)<2||sum(arr,x=>x)!==S||sum(arr,x=>x*x)!==Q||sum(arr,F)!==base+z)throw Error([R,z,base,sum(arr,F),S,Q]);
 checks++;
 }
 }return checks;
};
console.log(replay()); // 48420
```
