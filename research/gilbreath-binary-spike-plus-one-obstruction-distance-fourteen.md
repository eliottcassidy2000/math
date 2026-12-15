# The binary +1 spike bound fails at edge distance 14

The [all-depth bound through edge distance seven](https://github.com/eliottcassidy2000/math/blob/71ce3efb592928001bb9f5b11ce7058f73e9659a/research/gilbreath-single-spike-seven-edge-binary-certificate.md) does not extend to every fixed edge distance with the same constant. The binary word below, with a spike added at zero-based position 14, has background range 1. At depth 28, amplitude 29 gives actual value 1 at position 6, while the prescribed affine Rule 90 chart predicts −1. Every earlier row agrees. In that cell the eventual affine branch is H−30, so a uniform bound at this distance needs at least +2. This neither decides distances 8 through 13 nor shows +2 is sufficient at distance 14.

The search used the relaxed binary neighbor trace of the seven-edge proof. To turn the witness into a physical board, use the triangular nature of the unspiked neighbor: its time-t value is the left endpoint of the t-th XOR difference row on the first t+1 right-background bits. The newest bit has coefficient one, so each prescribed trace bit determines one new background bit uniquely. The replay below verifies the resulting board directly instead of relying on the search.

```js
const b=[..."1100001101000101000001100000000100010100111"].map(Number), j=14;
const fold=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
function replay(H){
  let a=b.slice(); a[j]+=H;
  let e=b.slice(0,j+1).reverse(), right=b.slice(j+1), r=b[j];
  e[0]=0;
  const bad=[];
  for(let t=0;t<28;t++){
    const h=right[0]; right=fold(right); r-=h;
    e=e.map((v,i)=>{
      if(!i)return 0;
      const s=(t&i)===i,u=(t&(i-1))===i-1,w=e[i-1];
      return s===u?Math.abs(v-w):h+(s?v-w:w-v);
    });
    a=fold(a);
    for(let i=0;i<=j;i++){
      const y=e[i]+((((t+1)&i)===i)?H+r:0), k=j-i;
      if(a[k]!==y)bad.push([t+1,k,y,a[k]]);
    }
  }
  return {bad,cell:a[6]};
}
if(JSON.stringify(replay(29).bad)!=="[[28,6,-1,1]]")throw Error("bad witness");
if(replay(30).bad.length||replay(30).cell!==0||replay(31).cell!==1)throw Error("bad branch");
```
