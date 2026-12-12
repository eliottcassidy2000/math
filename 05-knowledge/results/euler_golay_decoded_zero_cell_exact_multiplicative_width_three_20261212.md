# Three decoded-zero Golay factors reach every nonzero syndrome; two do not

Let S be the 89 nonzero syndromes of decoded centroid zero in the [standard cyclic field presentation](https://github.com/eliottcassidy2000/math/commit/5a592d43818132ba1ba9b0f6470f868dd594ac76). In the actual multiplicative field, not the quotient phase table,
```
|S|=89,   |S·S|=1706,   |S·S·S|=2047.
```
At depth three the least number of ordered witnesses at a syndrome is 222, the greatest is 793. These are finite exact certificates. They strengthen the [two-factor carry census](https://github.com/eliottcassidy2000/math/commit/0dfb33e439fd34642c3587fbea2b040919b60010) from how often the decoded center survives to how many steps suffice to reach the entire multiplicative board.

At depth two the support covers all 89 phases in center zero (already structurally: S is closed under Frobenius and squaring bijects S), 73 in each nonzero square center, and 74 in each nonsquare center. The corresponding ordered representation totals per center are 661,314,346. At depth three every center has all 89 phases. The totals per center are 38,479,29,918,30,672, respectively. The three-class form at every depth follows from Frobenius equivariance: 2 generates the squares mod23, and S is invariant under squaring; the center of a square is twice the center. No averaging over the two nonzero rails is needed.

## Compact exact replay

The syndrome field is represented by 11-bit polynomials. The quotient by the coordinate translation subgroup has 89 elements, but the convolution below takes place on all 2047 exponent addresses, retaining the carry.
```js
const mod=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a>>11)a^=mod;}return z;}
function pw(a,n){let z=1;while(n){if(n&1)z=mul(z,a);n>>=1;a=mul(a,a);}return z;}
if(pw(2,23)!==1||pw(3,23)===1||pw(3,89)===1||pw(3,2047)!==1) throw Error('orders');
const alpha=Array.from({length:23},(_,i)=>pw(2,i));
const log=new Map(Array.from({length:2047},(_,i)=>[pw(3,i),i]));
const S=[];
function enumerate(k,A,v,sum){
 if(A&&sum%23===0)S.push(log.get(v));
 if(A<3)for(let j=k;j<23;j++)enumerate(j+1,A+1,v^alpha[j],sum+j);
}
enumerate(0,0,0,0);
if(new Set(S).size!==89||S.some(x=>x===undefined))throw Error('zero cell');
const alphaLog=log.get(2);
let a=Array(2047).fill(0);a[0]=1;
for(let k=1;k<=3;k++){
 let b=Array(2047).fill(0);
 for(let i=0;i<2047;i++)if(a[i])for(const s of S)b[(i+s)%2047]+=a[i];
 a=b;
 let counts=[],totals=[];
 for(const c of [0,1,5]){
  const f=S.map(s=>a[(s+c*alphaLog)%2047]);
  counts.push(f.filter(x=>x>0).length);
  totals.push(f.reduce((x,y)=>x+y,0));
 }
 const summary=[a.filter(x=>x>0).length, Math.min(...a),Math.max(...a),counts,totals];
 const answers=[
  [89,0,1,[89,0,0],[89,0,0]],
  [1706,0,23,[89,73,74],[661,314,346]],
  [2047,222,793,[89,89,89],[38479,29918,30672]]
 ];
 if(JSON.stringify(summary)!==JSON.stringify(answers[k-1]))throw Error([k,summary]);
}
```

The contrast with a gauge change is exact. The genuine homomorphic zero cell ker m from [the eight-charge dictionary](https://github.com/eliottcassidy2000/math/commit/11744507d7024ef8ab8db401c9858fc00a09264f) remains an 89-element subgroup at every product depth. The decoded zero cell has the same phase addresses, yet three independent factors fill the whole field. This is a finite compositional difference, not a conclusion about the infinite tournament or an absolute shtuka.
