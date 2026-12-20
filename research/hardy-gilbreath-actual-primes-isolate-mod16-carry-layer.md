# Two actual prime windows isolate the mod-16 second-carry layer

[Riemann and Euclid's dyadic carry ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/b638116764979e64add20f383ce564b33104e749/abstract-concepts/gilbreath-dyadic-all-precision-carry-ledger.md) counts the new mod-16 parity slots. [Gauss's mod-8 example](https://github.com/eliottcassidy2000/math/blob/fac5f577de00b40bf38bfe0b4c88c7e85f48832b/research/gauss-gilbreath-dyadic-mod-eight-first-carry-ledger.md) isolates the first carry layer on consecutive primes. Here the second carry layer can also be isolated at depth seven, **with actual prime adjacency**.

```
204973,204979,204983,205019,205031,205033,205043,205063,205069
844157,844163,844183,844187,844199,844201,844243,844247,844253
```
Both spans are 96 and the ordered prime residues mod 16 are (13,3,7,11,7,9,3,7,13). With g denoting half-gaps, use signed forward differences D at the top. Write F_c for the sum of the signed negative-part contributions times 2 over Pascal slots of 2-adic valuation c. Here there are no slots with valuation ≥3. The values are
```
start      D^7 g    F_0   F_1    F_2    actual apex
204973       −154    402   −48   −200        0
844157        630     82  −368   −336        8
```
The linear contribution and each of the first two fold sums agree **individually** mod 16; the third flips the apex by eight. This is only an interior witness, not a first-column counterexample to Gilbreath.

At general depth 2^k−1 the valuation-two slots split into one two-carry run or two single-carry runs. The first gives (k−2)3^(k−2) for k≥3: choose the starting position, allow three digit pairs to propagate, and use the ordinary three choices elsewhere. The disjoint case gives binom(k−2,2)3^(k−4) for k≥4. At k=3 the three slots are Pascal (m,i)=(4,1),(4,3),(6,3). They are precisely where the witness has an odd difference in the combined valuation-two fold read.

## Replay

Trial-divide every site in the two displayed intervals to verify adjacency. The deterministic search below is a separate reproducible way to find the pair: it indexes prior windows by span, ordered marks, and the three lower residues, and asks for a complementary value of the last layer. No conjecture on prime patterns enters.

```js
const D=7,N=1200000,A=new Uint8Array(N/2);
for(let p=3;p*p<=N;p+=2)if(!A[p>>1])for(let i=p*p;i<N;i+=2*p)A[i>>1]=1;
const B=[[1]];for(let m=1;m<=D;m++)B.push(Array.from({length:m+1},(_,i)=>(B[m-1][i-1]||0)+(B[m-1][i]||0)));
let a=[],S=new Map;
for(let p=3;p<N;p+=2)if(!A[p>>1]){
 a.push(p);if(a.length>D+2)a.shift();if(a.length<D+2)continue;
 let g=a.slice(1).map((z,i)=>(z-a[i])/2),v=[0,0,0],L=g.reduce((s,x,i)=>s+(-1)**(D-i)*B[D][i]*x,0);
 for(let m=D-1;m>=0;m--){
  g=g.slice(1).map((z,i)=>{
    const q=g[i]-z,h=B[m][i],l=h&1?0:h&2?1:h&4?2:3;
    if(q>0&&l<3)v[l]+=2*(-1)**(m-i)*h*q;
    return Math.abs(q);
  });
 }
 if(((L+v.reduce((x,y)=>x+y,0)-g[0])&15))throw Error('ledger');
 const key=(p-a[0])+","+a.map(x=>x%16).join()+","+[L,...v.slice(0,2)].map(x=>x&15).join(),at=(v[2]&8)?1:0;
 let s=S.get(key);if(!s){s=[];S.set(key,s);}
 if(s[1-at]){console.log([s[1-at],[a,L,v,g[0]]]);break;}if(!s[at])s[at]=[a.slice(),L,v,g[0]];
}
```
