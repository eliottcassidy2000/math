# A marked wall bit and the smallest dyadic first-exit alias

The [interior dyadic height obstruction](https://github.com/eliottcassidy2000/math/blob/ee7346efeed5213b3f9265648778ef4322234a19/research/gilbreath-dyadic-height-one-bit-prime-wheel-alias.md) has a separate version in the one-odd-wall model. Here **every earlier left height is 1**, the left and right input positions agree after translation, and the full input tape agrees mod 4. A first exit at depth eight still occurs on one tape but not on the other, even with genuine consecutive-prime gaps to the right of the synthetic wall seed.

## Which bit to read

Use a synthetic odd left entry w₁=1 in the first difference row, with remaining entries 2g₀,2g₁,… for positive integer half-gaps g. Let b_t be the first entry after t iterates of full absolute differencing on g, and write
```
w_(t+2)=|w_(t+1)−2b_t|,  C_t=[w_(t+1)<2b_t].
```
Modulo 4, the left wall is represented by ±1 and its sign at depth n is
```
(-1)^( Σ_(t=0)^(n−2) C_t + Σ_(t=0)^(n−2) b_t ).
```
Each step adds the comparison bit and the parity of its half-gap driver. The latter evolves linearly mod 2. At n=2^r, the polynomial of the second sum is Σ_(t=0)^(n−2)(1+X)^t=Σ_(t=0)^(n−2)X^t over F₂. Therefore the parity of the half-span from the first odd input to the right endpoint calibrates the answer; the only extra report is the **XOR of the signed comparisons on the marked left boundary**. It distinguishes exact height 1 from exact height 3 (or their congruence classes if larger odd heights are allowed).

If the task is genuinely first exit and all prior heights are certified 1, the last comparison alone is enough in addition to the parity tape: at earlier steps b_t∈{0,1}, so C_t=b_t. Equivalently, for the first-exit predicate read the single threshold b_t≥2 at the queried depth: height remains 1 iff b_t=0 or 1, and is exactly 3 iff b_t=2. This does not equate a later return to 1 with absence of an earlier exit.

## Minimal example on the dyadic wall

The two half-gap words
```
(1,2,4,3,2,3,3)       (1,2,4,3,2,1,5)
```
have the same half-span 18, coincide mod 2 at every position, and yield seven initial left heights 1, followed by 1 and 3 respectively at full depth eight. Their odd-offset union relative to the first odd input is {0,2,6,14,20,24,26,30,36}. It is admissible, even jointly: the residue choice 17 omits divisibility at every prime ≤9, and above 9 there are fewer offsets than residues. Both individual shapes occur as actual consecutive-prime blocks, starting at **458957** and **29597417**; the search below finds these as their first occurrences through 50 million. Both starts are 1 mod 4. The preceding even vertex is synthetic (first odd prime minus one), not the prime 2. These blocks therefore do not claim a failure of Gilbreath.

At full depth 2 the span fixes the sole half-gap. At depth 4 the requirement of all earlier left heights 1 forces g₀=1 and g₁∈{1,2}, so the parity list fixes g₁ and the span fixes g₂. Thus depth eight is the first possible dyadic ambiguity under these locks. The composition replay proves the common-wheel span 36 is minimal at depth eight: it enumerates all positive seven-part compositions of each smaller half-span, keeps the complete parity list and endpoint sum, and tests the union of the two templates. As such a union has at most 14 sites, the primes through 13 are sufficient. Without the wheel the minimum span is 22; that first pair fills all three residue classes mod 3 and cannot be moved into an odd-prime window as an admissible shape.

## Exact replay

```js
console.log((()=>{
function wall(h){
 let L=[1,...h.map(x=>2*x)], out=[1];
 while(L.length>1){L=L.slice(1).map((a,i)=>Math.abs(a-L[i]));out.push(L[0]);}
 return out;
}
function go(n,maxS){
 let found=null;
 for(let S=n-1;S<=maxS&&!found;S++){
  const A=new Map,B=new Map();let done=0;
  function dfs(h,s){
   if(h.length===n-1){
     if(s!==0)return;done++;
     const w=wall(h);if(w.slice(0,-1).some(x=>x!==1)||![1,3].includes(w.at(-1)))return;
     const k=h.map(x=>x&1).join(""), x=w.at(-1)===1?A:B,y=x===A?B:A;
     const o=g=>g.reduce((a,x)=>[...a,a.at(-1)+2*x],[0]);
     const adm=t=>[3,5,7,11,13].every(p=>new Set(t.map(x=>x%p)).size<p);
     if(!adm(o(h)))return;
     for(const v of y.get(k)||[])if(adm([...o(v),...o(h)])){
       if(!found)found={n,S,pair:[h,v],wall:[w,wall(v)],offsets:[o(h),o(v)]};break;
     }
     if(!x.has(k))x.set(k,[]);x.get(k).push(h);return;
   }
   for(let a=1;a<=s-(n-2-h.length);a++)dfs([...h,a],s-a);
  }dfs([],S);
 }
 return found;
}
return go(8,40);
})());
console.log((()=>{
const shapes=[[0,2,6,14,20,24,30,36],[0,2,6,14,20,24,26,36]], union=[...new Set(shapes.flat())];
const N=50000000,C=new Uint8Array(N+37);C[0]=C[1]=1;
for(let p=2;p*p<C.length;p++)if(!C[p])for(let j=p*p;j<C.length;j+=p)C[j]=1;
let found=[null,null],both=null,noncon=[null,null];
for(let a=3;a<=N;a+=2){if(C[a]||C[a+2]||C[a+6]||C[a+14]||C[a+20]||C[a+24]||C[a+36])continue;
 if(both===null&&union.every(x=>!C[a+x]))both=a;
 for(let k=0;k<2;k++)if(shapes[k].every(x=>!C[a+x])){
  if(noncon[k]===null)noncon[k]=a;
  let T=true;for(let j=0;j<=36;j+=2)if(!C[a+j]&&!shapes[k].includes(j)){T=false;break;}
  if(T&&found[k]===null)found[k]=a;
 }
 if(both!==null&&found.every(a=>a!==null))break;
}return {found,both,noncon};
})());
```
