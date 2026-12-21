# Cap 38 is the first five-mark cap requiring five adaptive bits

In the named boundary model of [Hardy's five-mark question](https://github.com/eliottcassidy2000/math/blob/3b4d389f2b255ca9a03017bf60541fea11e3c604/research/hardy-gilbreath-five-marked-boundary-five-adaptive-bits.md), the exact onset is C=38, improving the previous explicit witness at [cap 56](https://github.com/eliottcassidy2000/math/blob/548a027f9c4ae04ccce91fb88d2bbe63d1547935/research/lagrange-gilbreath-five-boundary-marks-sharp-five-at-cap56.md). Full finite observer closure rules out caps 34 and 36. Caps ≤32 cannot require five because at even cap the current parity is determined by the marked start, and the [strict-entry shelter theorem](https://github.com/eliottcassidy2000/math/blob/04b82804bea5074ff200e65b5fd4112056335d35/research/riemann-gilbreath-arbitrary-cap-extreme-shelters.md) excludes the maximum. At odd cap the new extremal input, and hence the new driver, is recovered using just its parity.

## Explicit cap-38 witness

Use marks (16,5,35,1,1). The first 38 exact reports are (16, 11, 19, 15, 15, 12, 12, 10, 10, 9, 9, 9, 9, 8, 8, 8, 8, 7, 7, 7, 7, 6, 6, 6, 6, 5, 5, 5, 5, 4, 4, 4, 4, 3, 3, 3, 3, 2). The following extreme tails (1 denotes 38) give that common history and the listed next driver:
```
1100111011001110110011101010100101 -> 0
0100010001000100010001000100010001 -> 2
1100111011001110110011101010100110 -> 4
1100111011001110110011101010100010 -> 8
1100111011001110110011101010100111 -> 16
1100110100110010110011010101010010 -> 18
1100111101110100110011110111010010 -> 28
0100010001000100010001000100010000 -> 32
```
Among these the subset {0,2,4,8,16,32} forces five digit reads along the all-zero reply branch, as every useful bit isolates just one rival. Given parity there are only five positions to read at cap 38, so the worst-case cost is exactly five. The eight displayed tails were verified by direct absolute-difference folding, separately from the observer.

## Finite exclusion of all smaller possible caps

Use [Euler's skew-state observer](https://github.com/eliottcassidy2000/math/blob/20ee0bb19d12baada0329752c78abea09681625c/research/euler-gilbreath-many-marks-next-driver-candidate-cap.md), as for the [four-mark minimal cap 22](https://github.com/eliottcassidy2000/math/blob/acb1c7064a4b77bc59fc067a1e330050cbc019d2/research/riemann-gilbreath-four-marks-first-four-bit-cap22.md). Partition the starts by the unordered pair {u,C−u} of possible innermost marked values. No transition leaves its partition; this reduces peak memory. Different full histories reaching identical sets of skew states are equivalent for future reports, since the next new extreme independently forces either inner polarity via the triangular Pascal formula. Close each partition from *all* true marked starts under every possible next report. Test the exact adaptive decision tree for each output fiber of at least six values; smaller fibers never need five. This gives 5,274,410 reachable sets at 34 and 6,872,921 at 36, all with cost at most four. At 38 the first partition already contains the witness above. The counts are entire closures at the excluded caps, not depth-limited searches.
```js
function solve5(C){
 const M=C+1,P=M**4, enc=(a,b,c,d,e)=>(((a*M+b)*M+c)*M+d)*M+e;
 function move(k,flip){let e=k%M;k=(k-e)/M;let d=k%M;k=(k-d)/M;let c=k%M;k=(k-c)/M;let b=k%M,k0=(k-b)/M;
   let z=flip?C-e:e,y=Math.abs(d-z),x=Math.abs(c-y),v=Math.abs(b-x),t=Math.abs(k0-v);return enc(t,v,x,y,z);}
 function cost(a){const memo={};function f(s){if((s&(s-1))===0)return 0;if(memo[s]!==undefined)return memo[s];let k=99;for(let b=2;b<C;b*=2){let z=0;for(let i=0;i<a.length;i++)if((s>>i&1)&&(a[i]&b))z|=1<<i;if(z&&z!==s)k=Math.min(k,1+Math.max(f(z),f(s^z)))}return memo[s]=k}return f((1<<a.length)-1)}
 let total=0, counts=[];
 for(let u=1;u<=C/2;u++){
  const seen=new Set(), q=[];function add(A,par,arg){let z=A.length===1?A[0]:A.join(",");if(!seen.has(z)){seen.add(z);q.push([A,par,arg])}}
  for(let e of (2*u===C?[u]:[u,C-u]))for(let a=1;a<C;a++)for(let b=1;b<C;b++)for(let c=1;c<C;c++)for(let d=1;d<C;d++){
   let f=Math.abs(b-a),g=Math.abs(c-b),h=Math.abs(d-c),i=Math.abs(e-d),x=Math.abs(g-f),y=Math.abs(h-g),z=Math.abs(i-h),v=Math.abs(y-x),w=Math.abs(z-y);
   add([enc(Math.abs(w-v),w,z,i,e)],-1,[a,b,c,d,e]);}
  for(let i=0;i<q.length;i++){let g=new Map();for(let k of q[i][0])for(let e=0;e<2;e++){let v=move(k,e),x=(v/P)|0;if(!g.has(x))g.set(x,new Set());g.get(x).add(v)}
   if(g.size>=6&&cost([...g.keys()])>=5){let history=[],j=i;while(q[j][1]>=0){history.push(q[j][2]);j=q[j][1]}return {C,u,marks:q[j][2],history:history.reverse(),z:[...g.keys()],i,counts}}
   for(let [x,s] of g)add([...s].sort((a,b)=>a-b),i,x);
  }
  counts.push(q.length); total+=q.length;
 }
 return {C,total,counts};
}
const a=solve5(34), b=solve5(36), c=solve5(38);
if(a.total!==5274410 || b.total!==6872921 || !c.z) throw Error("closure");
console.log(a,b,c);
```

This is the exact threshold in the controlled boundary model; it neither supplies a prime-side cap nor proves that any such strip occurs on the prime wall.
