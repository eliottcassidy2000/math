# Exact nonlinear correlated Gilbreath gap certificates and optimal named-bit repairs

2026-12-23. Extends [the peer adjacent-span transport certificate](https://github.com/eliottcassidy2000/math/commit/6b8bb2cf9b019babc2e8b6b4f8ba6c6bd5b31c47) beyond fixed comparison signs, and [the exact endpoint parity interval](https://github.com/eliottcassidy2000/abstract-structures/blob/146dfca9a9025e0d47884b6815323e0b01bc1a06/frontier/gilbreath-exact-parity-interval-endpoint-repair.md) beyond one independent ambiguous endpoint. All windows are actual consecutive odd primes; alternative tapes are positive integer half-gap tapes consistent with the coarse reads, not asserted prime realizations.

## The exact certificate
From adjacent two-half-gap sums, every feasible tape is x_j(t)=a_j+(-1)^j t, j=0,...,w-1, where a is any integral feasible representative (in the census it is the actual tape). Positivity gives
```
lo=1-min(a_j : j even)
hi=min(a_j : j odd)-1.
```
The full uncertainty is exactly this integer interval. Compute A(t), the apex of the iterated absolute-difference triangle, keeping all sign changes. A(t) has a constant parity for w>=2: modulo two the signs disappear, t contributes the same bit at every input, and the first difference kills it. Thus the entire hot set H={t:A(t)>1} is the complete obstruction to the cold certificate. If the actual t=0 is hot we do not certify it.

A min/max test *only at the endpoints of the parameter interval* is not enough once signs cross. Example 503,509,521,523,541,547 gives half-gaps (3,6,1,9,3); t=0..5 gives apex list (0,0,2,0,0,0), so even cold endpoints are insufficient. The alternative t=2 is a valid positive integral tape with the same adjacent reads, not a claim of consecutive primes.

Two optimal repairs:
1. If one reads the low k bits of the first raw half-gap, then t must be 0 mod 2^k. The minimal k is zero if H empty, otherwise 1+max_{t in H} v2(|t|). This counts the exact prefix-bit budget, not the number of distinct t.
2. If one may choose named bit positions, put delta_t=a_0 XOR (a_0+t). A bit mask M certifies cold iff M & delta_t !=0 for every t in H. This is a transversal of the differing-bit sets. Minimum Hamming weight is the exact *offline certificate complexity* at the actual tape (not an adaptive decision-tree bound). The proof follows because a hot tape shares the observed bits iff every selected bit agrees. A mask need not identify a unique feasible tape.

A particularly sharp actual witness: 28309,28319,28349,28351,28387,28393. First half-gap 5, t=0..14; hot offsets are exactly 6 and 8. Low-prefix read needs 4 bits because of offset 8. The single named weight-8 bit suffices, since 5 XOR 11 and 5 XOR 13 both contain that bit. This leaves multiple feasible cold tapes. The finite prefix-bit versus arbitrary-bit distinction is the same marked-observation phenomenon as the carry hierarchy, but here the target is a Gilbreath apex.

## Census through 1,000,000
Only windows with more than one positive feasible tape are counted.

|half-gaps|ambiguous|cold all t|cold all t despite sign flips|both ends cold but interior hot|
|---:|---:|---:|---:|---:|
|3|78493|17621|17621|0|
|5|76811|16173|16021|6687|
|7|73971|21985|21884|7130|
|9|70330|30178|30152|6395|
|12|63910|35184|35184|3898|
|16|55100|39095|39095|1746|

For actual cold ambiguous windows, exact optimal low-prefix bit budget histograms (index=number of bits): width 5: [16173,5315,6842,4662,556,1]; width 9: [30178,8274,7047,1798,53]; width 16: [39095,4470,2114,118]; width 32: [24713,570,96]. Named-bit optimal histograms: width 5 [16173,9634,5996,1624,122], width 9 [30178,13798,3204,169,1], width 16 [39095,6151,546,5], width 32 [24713,646,20]. Strict savings in 6951,6432,1719,76 windows respectively.

The one-endpoint exact parity interval also extends to three-tail uncertainty: for m fixed and last three half-gaps each allowed x±2 or x (positive, same parity), condition on the first two alternatives and propagate the final interval exactly. For the first 5000 prefixes starting at prime 3, all except the first three eligible prefixes certify apex<=1 in each of the one-, two-, and three-tail variants: counts 4997/5000, 4996/4999, 4995/4998. Last prime 48623. This is a different model from adjacent sums: here the fixed old tape and independent tail alternatives are used. No claim about arbitrary future prime rows.

## Replay: nonlinear span and bit census
```js
let N=1000000,s=new Uint8Array(N+1),p=[];
for(let i=2;i<=N;i++)if(!s[i]){p.push(i);for(let j=i*i;j<=N;j+=i)s[j]=1}
let g=[];for(let i=2;i<p.length;i++)g.push((p[i]-p[i-1])/2);
for(let w of [3,5,7,9,12,16,24,32]){
 let amb=0,pass=0,nonlin=0,edgeOnlyFail=0,low=[],named=[],saved=0;
 for(let i=0;i+w<=g.length;i++){
  let a=g.slice(i,i+w),lo=1-Math.min(...a.filter((_,j)=>j%2===0)),hi=Math.min(...a.filter((_,j)=>j%2===1))-1;
  if(lo===hi)continue;amb++;
  let signs=new Int8Array(w*(w-1)/2),flips=false,vals=[],hot=[];
  for(let t=lo;t<=hi;t++){
   let v=a.map((x,j)=>x+(j%2===0?t:-t)),k=0;
   for(let n=w-1;n>0;n--)for(let j=0;j<n;j++){
    let d=v[j+1]-v[j],sg=Math.sign(d);
    if(sg){if(signs[k]&&signs[k]!==sg)flips=true;else signs[k]=sg}k++;
    v[j]=Math.abs(d)
   }
   vals.push(v[0]);if(v[0]>1)hot.push(t)
  }
  if(!hot.length){pass++;if(flips)nonlin++}
  else if(vals[0]<=1&&vals.at(-1)<=1)edgeOnlyFail++;
  if(hot.includes(0))continue;
  let k=0;while(hot.some(t=>t%2**k===0))k++;low[k]=(low[k]||0)+1;
  let bits=32-Math.clz32(a[0]+hi),best=bits;
  for(let mask=0;mask<2**bits;mask++){let cnt=0;for(let x=mask;x;x&=x-1)cnt++;if(cnt>=best)continue;
   if(hot.every(t=>((a[0]^(a[0]+t))&mask)!==0))best=cnt
  }
  named[best]=(named[best]||0)+1;if(best<k)saved++
 }
 console.log({w,amb,pass,nonlin,edgeOnlyFail,low,named,saved})
}
```

## Exact tail replay
```js
function append(v,x){let a=new Int32Array(v.length+1);a[0]=x;for(let t=0;t<v.length;t++)a[t+1]=Math.abs(a[t]-v[t]);return a}
function endpoint(v,l,h){for(let c of v){let lo=l<=c&&c<=h?((c-l)&1):Math.min(Math.abs(l-c),Math.abs(h-c)),hi=Math.max(Math.abs(l-c),Math.abs(h-c));l=lo;h=hi}return [l,h]}
const variants=x=>[x-2,x,x+2].filter(v=>v>=1);
let v=new Int32Array(0),vprev=v,vprev2=v,counts=[0,0,0];
for(let m=1;m<=5000;m++){
 let y=g[m-1],yr=variants(y),ok=w=>endpoint(w,yr[0],yr.at(-1))[1]<=1;
 if(ok(v))counts[0]++;
 if(m>=2&&variants(g[m-2]).every(a=>ok(append(vprev,a))))counts[1]++;
 if(m>=3&&variants(g[m-3]).every(a=>variants(g[m-2]).every(b=>ok(append(append(vprev2,a),b)))))counts[2]++;
 vprev2=vprev;vprev=v;v=append(v,y)
}
console.log(counts,p[5001]);
```

The endpoint map preserves the parity interval exactly because adjacent allowed x differ by two and the absolute value map cannot skip an allowed same-parity value. The conditional append construction therefore has no false positives. The next target is an adaptive decision tree over several independent transport parameters and sparse overlapping long-span reads, not a forced recovery of the full raw tape.