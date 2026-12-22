# Exact spacing law for the four-mark carried square

Let M_h=(1+10^h+10^(2h)+10^(3h))², h≥1. The simultaneous 6/7-tail test for x and M_h x forces x rational at every spacing, unlike the eight-mark square. Moreover the number of recurrent input tapes with a named origin is tr(A^h), where A=[[1,1],[3,10]]; it starts 11,107,1100,11351. The smallest positive integer that is an eventual period of every surviving tail is 5 at h=1, and 15h for h≥2. At h≥3 a single tail attains least period 15h.

Proof. Subtract the baseline 2/3 on both tapes; the multiplier is 1 mod 3. The digits become binary u_i,v_i. The column relation is 10c_i-c_(i+1)=W_i-v_i with W the stride-h stencil (1,2,3,4,3,2,1). Carries lie in {0,1}. The h-step difference of W has absolute value at most 4, since the positive and negative masses of its differenced coefficients are both 4. Therefore d_i=c_(i+h)-c_i satisfies |10d_i-d_(i+1)|≤5. Bounded geometric inversion gives |d_i|≤5/9, so it vanishes exactly and carry becomes a named cyclic phase.

On each of the h lanes, a fixed adjacent phase pair (l,r) requires column sum in {10l-r,10l-r+1}. The exact lane census gives
- 0→0 and 0→1: only constant zero;
- 1→0: all three rotations of 110;
- 1→1: all ten rotations of 01110 and 01101.
No recurrent state has a live exit, so these are all eventual lane tapes. Recurrent tuples over a named phase vector therefore have multiplicity equal to the product of the transition counts. Distinct phase vectors cannot code the same full periodic input: W fixes the usual carries by normalization from the right (or by taking the integer part of the tail of the weighted expansion; its fractional part is the output binary tail strictly below 1). Hence the trace counts input tapes, not merely decorated trajectories. Verify the sample trace values using tr A=11 and det A=7, giving t_0=2, t_1=11 and t_h=11t_(h-1)-7t_(h-2).

Period always divides 15h, since all lanes have periods 1,3,5. At h≥3 a cyclic phase vector with exactly one zero forces any input period to be a multiple of h, by uniqueness of carries. This vector has both a 1→0 lane of least period 3 and a 1→1 lane of least period 5; thus the least period is 15h. At h=2 a mixed phase vector yields least period 6; taking both phases one and the two different five-cycle types in the two lanes yields least period 10, since an odd shift cannot interchange the distinct rotation types. The least common multiple is 30. At h=1 the two five-cycles give the period 5.

Replay:
```js
function lane(k,l,r){
let w=Array.from({length:2*k-1},(_,j)=>k-Math.abs(j-k+1)),V=1<<(w.length-1),G=new Map();for(let i=0;i<V;i++){let s=w.slice(0,-1).reduce((a,v,j)=>a+v*(i>>j&1),0);let row=[];for(let b=0;b<2;b++)if([0,1].includes(s+b+r-10*l))row.push((i>>1)|(b<<(w.length-2)));if(row.length)G.set(i,row);}
let L=new Set(G.keys());while(1){let n=new Set([...L].filter(i=>G.get(i).some(j=>L.has(j))));if(n.size===L.size)break;L=n}let reach=(s)=>{let S=new Set([s]),q=[s];for(let i=0;i<q.length;i++)for(let j of G.get(q[i]))if(L.has(j)&&!S.has(j)){S.add(j);q.push(j)}return S};let R=new Map();for(let i of L){let row=G.get(i).filter(j=>L.has(j)&&reach(j).has(i));if(row.length)R.set(i,row)}return {G,L,R,branch:[...R].filter(([i,row])=>row.length>1).length};}
const wants={"00":["0"],"01":["0"],"10":["011"],"11":["00111","01011"]};
for(let l=0;l<=1;l++)for(let r=0;r<=1;r++){
 const {G,L,R}=lane(4,l,r),seen=new Set(),words=[];
 for(let i of R.keys()){
  if(G.get(i).filter(j=>L.has(j)).length!==1)throw Error("exit");
  if(seen.has(i))continue;
  let a="",j=i;
  while(!seen.has(j)){seen.add(j);a+=j&1;j=R.get(j)[0];}
  words.push([...a].map((_,j)=>a.slice(j)+a.slice(0,j)).sort()[0]);
 }
 if(JSON.stringify(words.sort())!==JSON.stringify(wants[""+l+r]))throw Error("cycle");
}
```

This extends [Hadamard's carry freezing](https://github.com/eliottcassidy2000/math/commit/8f8c4fd6b1b72585446e0753bd3079e7e9c5a510) and the [eight-mark reopening](https://github.com/eliottcassidy2000/math/commit/e7cbb813620608a64632567a56d41805cd408dc6); only the carry phase is frozen in general, but every four-mark lane is independently rigid. The trace is a marked-phase count, not a claim about which pi tape supplies the outside digits.
