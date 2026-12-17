# The unsigned overlap jet needs a seam sign

Two adjacent width \(2r+1\) strict windows with normalized stencil \((1-z^2)^r\), up to overall sign in each actual comparison, give two separately centered tracks but lose their separation \(h\), as in the [sharp prime-wheel result](https://github.com/eliottcassidy2000/math/blob/152f9363421c804ec39589adece076fa5edee763/research/gilbreath-adjacent-krawtchouk-charts-seam-and-sharp-prime-wheel.md). A [common-origin reading of one named child](https://github.com/eliottcassidy2000/math/blob/61b5e751eb5e430d6fb60914e49039a8f2b116d6/research/gilbreath-adjacent-krawtchouk-common-origin-eta-seam.md) needs only one signed quadratic moment. Here the additional probe is different: read the next-depth **unsigned apex of the union**, not either child separately.

**Theorem.** The eventual polynomial jet of the union at degree \(r+1\), with origin at the first site, always recovers the seam. A degree-two jet suffices if the ordinary child apices differ, and otherwise leaves at most two choices. If the actual first stencil weights in the children have opposite signs, degree \(r\) already suffices. The degree-two bound fails for strict tapes, and degree three is sharp when \(r=2\).

Let \(\mu\) and \(\nu\) be the two weighted centered child measures with signs chosen by the strict comparisons (their first moments \(a_1,b_1\) are positive). These signs can also be recovered from the centered tracks by making each first moment positive. Give the first tape origin coordinate zero and let \(\nu_h\) denote the second measure translated by \(h\). For \((t+x)^d\) each strict comparison within a child has the same eventual sign as on the original tape: its moment of order zero vanishes and its moment of order one is nonzero. Thus the next absolute fold reports the first \(d\) moments of \(g_h=\nu_h-\mu\), up to one common sign. Write \(a_k,b_k\) for centered child moments. In particular
\[
g_h(x)=b_1-a_1,\qquad g_h(x^2)=b_2-a_2+2h b_1.
\]
When the first expression is nonzero it chooses the orientation. When it is zero, the degree-two read is the absolute value of the affine expression in \(h\). Its only potential rival is the reflection across \(h_0=(a_2-b_2)/(2b_1)\).

**How to recover the missing sign without measuring a child.** Let the even-track positions be \(e_0<\cdots<e_r\) and set \(P(x)=\prod_{i=0}^r(x-e_i)\). Then \(\mu(P)=0\). The interleaved odd sites each lie in successive gaps between the roots (the last beyond the last root), so their values of \(P\) alternate in sign. The signed weights of \(\nu_h\) alternate too. Hence \(g_h(P)=\nu_h(P)\) is nonzero and has a sign known in advance from the first odd-track weight and \(r\). Orient the observed moments with that sign and solve for \(h\) in the second-moment equation. If the first weights are opposite, use instead \(P(x)=\prod_{i=1}^r(x-e_i)\). The only even contribution is from \(e_0\), and has the opposite sign to all odd weighted contributions. This degree-\(r\) polynomial still gives a fixed strict sign for \(g_h(P)\).

For \(r=2\) the two strict tapes
```
(0,42,72,117,135,183)
(0,44,72,119,135,185)
```
have identical centered tracks, both ordinary child apices 9, and both union square jets 18. Their union cubic jets are respectively \(54t+1285470\) and \(54t-1332612\). Scaling each tape by 30 makes each shape prime-admissible without changing the tie or its resolution. No actual-prime realization follows.

### 73 actual eight-prime packets: one admissible quadratic rival

Extend the earlier scan through last prime <100,000,000. Of the 73 strict paired packets, 25 have equal child apices. In just two of these the reflected separation is a nonzero integer shift retaining strictness, order and both original child signs. For the first, starting at 36,862,207, the rival shifts the odd track by 4 and fails the wheel at 3. For the second, starting at 90,203,231, the two centered shape candidates are
```
(0,18,56,72,96,108,122,128)
(0,30,56,84,96,120,122,140)
```
and both pass the wheel at \(2,3,5,7\). The union square jets both equal 24, while the union cubic jets are \(72t+256560\) and \(72t-377376\). The second shape does not consist of primes at that origin (e.g. 90,203,315). Admissibility is not evidence of an actual alias. This test holds the sign of each original child fixed; the general theorem handles all sign-normalized centered tracks.

```js
const jet=function jet(x,k){const n=x.length;let row=x.map((u,i)=>({c:x.map((_,j)=>BigInt(i===j)),mom:Array.from({length:k+1},(_,j)=>BigInt(u)**BigInt(j))}));while(row.length>1)row=row.slice(1).map(({c,mom},i)=>{let d=mom.map((v,j)=>v-row[i].mom[j]),v=d.find(v=>v!==0n),s=v===undefined?1n:v>0n?1n:-1n;return {c:c.map((v,j)=>s*(v-row[i].c[j])),mom:d.map(v=>s*v)}});return row[0];};
const X=[[0,42,72,117,135,183],[0,44,72,119,135,185]];
const Y=[[0,18,56,72,96,108,122,128],[0,30,56,84,96,120,122,140]];
if(X.map(x=>jet(x,3).mom.join()).join(';')!=='0,0,18,1285470;0,0,18,-1332612')throw Error('width5');
if(Y.map(x=>jet(x,3).mom.join()).join(';')!=='0,0,24,256560;0,0,24,-377376')throw Error('width7');
const M=100_000_000,c=new Uint8Array(M/2),a=new Int32Array(7),b=new Float64Array(7),v=new Int32Array(8);
const pow=Array.from({length:7},(_,i)=>64**i),target=1-3*64**2+3*64**4-64**6;
for(let i=3;i*i<M;i+=2)if(!c[i>>1])for(let j=i*i;j<M;j+=2*i)c[j>>1]=1;
function test(w,k){
 for(let j=0;j<7;j++){a[j]=w[k+j];b[j]=pow[j];}
 for(let h=6;h>=1;h--)for(let j=0;j<h;j++){
  const s=Math.sign(a[j+1]-a[j]);if(!s)return null;
  a[j]=s*(a[j+1]-a[j]);b[j]=s*(b[j+1]-b[j]);
 }
 return Math.abs(b[0])===Math.abs(target)?[a[0],b[0]/target]:null;
}
let len=0,total=0,prev=null,ties=0,good=[];
const mom=(x,k,s)=>s*[1,-3,3,-1].reduce((a,t,i)=>a+t*(x[2*i+k]-x[0])**2,0);
for(let i=3;i<M;i+=2)if(!c[i>>1]){
 v.copyWithin(0,1);v[7]=i;if(++len<8)continue;
 const u=test(v,1);
 if(prev&&u){total++;if(prev[0]===u[0]){
  const dx=(mom(v,0,prev[1])-mom(v,1,u[1]))/u[0];
  const y=Array.from(v,(x,j)=>x+(j%2?dx:0));ties++;
  if(dx&&Number.isInteger(dx)&&y.every((x,j)=>!j||x>y[j-1])&&test(y,0)?.[1]===prev[1]&&test(y,1)?.[1]===u[1]){
   const blocked=[2,3,5,7].filter(p=>new Set(y.map(j=>j%p)).size===p);
   good.push([v[0],dx,blocked]);
  }
 }}
 prev=u;
}
if(total!==73||ties!==25||JSON.stringify(good)!=='[[36862207,4,[3]],[90203231,12,[]]]')throw Error('prime census');
```

This is a repair for two strict overlapping charts. Neither the stencil pattern nor the signed guard is assumed at the prime-2 wall.
