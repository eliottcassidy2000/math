# Width 25: the two labeled exact-width-24 witnesses are one orbit

The [gap-share and elapsed-share witnesses](https://github.com/eliottcassidy2000/math/blob/8d9cfd90319958648e0b7079da55e1cc46fd1e1c/research/rule30-width24-sharp-rates-width25-failure.md) are the same cyclic gap word: the second rotates the first by 12 gaps, or 39 center-zero samples. The corresponding phases 16 and 60 in [Euler's projected countdown](https://github.com/eliottcassidy2000/math/blob/25d9c8b3bc6e2c09d02120cde6a30dd5e2f82378/research/rule30-width25-all-phase-witness-countdown.md) therefore mark the same point (39+60=16 mod 83). They give one common raw forbidden block rather than two different obstructions.

Starting from **all 2^25 width-25 states**, at that phase the 44-sample prefix is feasible: 1,357 states remain. The projected width-24 restricted test cannot be substituted there. In the raw test the first failure occurs at sample **127**; the last four state counts are 854, 1060, 1299, 0. The shared width-25 forbidden word is
```
0100010000101000010100010000101010001000010101010001000010100001010101000100001010101000100001010000101000100001010100010000101
```
This is the shortest forbidden **prefix starting at that phase**. No claim is made about shortest suffixes, other starting phases or different optimizing periodic words. As always the exterior may choose any bit at each elementary tick, and the forced alternating center is conditional, not a claim about the singleton.

## Certificate and replay

At each sample take the exact image of all retained states whose right-near bit equals the required mark, through two elementary updates with alternating center. Each update branches independently on the exterior bit. The first empty set is therefore an unconditional finite tape obstruction within the forced-center width-25 strip. Bitset deduplication is exact.

```js
function full25(word,start,L) {
 const W=25,H=1<<(W-1),N=H*2,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|(e?H:0))))&M;
 const b=[...word].flatMap(g=>[1,...Array(+g).fill(0)]),A=new Uint8Array(N>>>3);
 let P=new Uint32Array(N),Q=new Uint32Array(N),k=N;const cnt=[];
 for(let j=0;j<L;j++){
  A.fill(0);let n=0,bit=b[(j+start)%b.length];
  for(let i=0;i<k;i++){
    const s=j?P[i]:i;
    if((s&1)!==bit)continue;
    let x=F(s,0,0),y=F(s,0,1);
    for(let z of [F(x,1,0),F(x,1,1),F(y,1,0),F(y,1,1)]){let d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}
  }
  [P,Q]=[Q,P];k=n;cnt.push(n);if(!n)break;
 }
 return cnt;
}

const x="13411134141341134111341411";
const y="41134111341411134111341413";
const tape=w=>[...w].map(g=>"1"+"0".repeat(+g)).join("");
if(x.slice(12)+x.slice(0,12)!==y || tape(x.slice(0,12)).length!==39)throw Error("rotation");
const u=tape(x).repeat(3).slice(16,16+127);
if(u!==tape(y).repeat(3).slice(60,60+127))throw Error("tape");
const a=full25(x,16,127);
if(a[43]!==1357||a.length!==127||a.slice(-4).join()!=="854,1060,1299,0")
 throw Error("raw cutoff");
```
