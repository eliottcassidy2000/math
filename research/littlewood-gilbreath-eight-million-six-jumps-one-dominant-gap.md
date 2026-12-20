# One actual prime gap supplies all six late deadline jumps

The [true eight-million-gap replay](https://github.com/eliottcassidy2000/math/blob/9bef9ff49c312fbaa488237aedb1c9789fa2ebf4/research/euclid-gilbreath-eight-million-actual-sharp-row174.md) has six increases from row 161 to row 174 in fourteen appends. Their newly appended half-gaps are small, but **all six hot right-edge cells trace uniquely to the same earlier half-gap 90** at zero-based gap index 5,417,984, between primes 93,685,439 and 93,685,619. The outlier was already more than 150 half-gaps behind the newly appended edge.

At a hot cell of value |a−b|>1, follow the larger of its two parents and record the smaller parent's value as a toll. The larger parent is unique and exceeds 1, so the process reaches one named raw gap. The hot value is the raw gap minus the sum of these exact (nonnegative, integer) tolls. This is a statement about the dominant branch, not about causally independent siblings.

| Append | Old depth | Entry height | Dominant raw gap | Total toll | Zero-toll steps | Initial straight steps from source |
|--:|--:|--:|--:|--:|--:|--:|
| 5,418,137 | 161 | 2 | 90 | 88 | 88 | 152 |
| 5,418,139 | 162 | 2 | 90 | 88 | 89 | 152 |
| 5,418,145 | 164 | 3 | 90 | 87 | 91 | 160 |
| 5,418,146 | 167 | 2 | 90 | 88 | 93 | 160 |
| 5,418,149 | 168 | 4 | 90 | 86 | 95 | 164 |
| 5,418,150 | 173 | 2 | 90 | 88 | 98 | 164 |

The first 152 straight steps are shared by all six backward traces, counted *forwards* from the source. Heights of the fixed-source column at depths 152, 160 and 164 are 12, 7 and 7. Thus six deadline changes do not require six distinct high spikes. They sample the same spike through three different lengths of its straight prefix and a short terminal fold.

## Dominant ancestor is not enough for a magnitude-sensitivity proof

The other member of this source's standard parity band is 88. In a local counterfactual replace the 90 by 88, keep every other actual input unchanged, and fold the same six cones at their original old depths. The entries become **0,0,1,0,4,2**, versus **2,2,3,2,4,2** on the true tape. The last two are *unchanged* even though the true dominant branch begins at this exact source. Changing the raw gap also changes the sibling tolls and can change the branch. This isolated substitution is a finite absolute-difference test; it need not pass the linked wheel or preserve any shifted prime positions.

The practical next test for the linked seven-prime certificate is to look for a jointly certified late collar that pins the *integer branch and sibling tolls*, not just the raw source, the endpoint or its Rule 90 parity. The result here is only about the actual named onset cones and an explicit synthetic perturbation. It does not rule out other high linked completions or prove infinite renewal.

## Replay

```js

function trace(){
 const N=5418150,L=93700000,S=new Uint8Array((L>>1)+1),P=new Int32Array(N+1);
 let n=0;for(let p=3;p<L&&n<=N;p+=2)if(!S[p>>1]){P[n++]=p;for(let q=p*p;q<L;q+=2*p)S[q>>1]=1}if(n!==N+1)throw Error(n);
 const changes=[[5418137,161,162],[5418139,162,164],[5418145,164,167],[5418146,167,168],[5418149,168,173],[5418150,173,174]],r=[];
 for(let [b,d,w] of changes){
  let lo=b-d-1,raw=Array.from({length:d+1},(_,i)=>(P[lo+i+1]-P[lo+i])/2),rows=[raw];for(let t=1;t<=d;t++){const a=rows[t-1];rows.push(a.slice(1).map((x,i)=>Math.abs(x-a[i])));}
  let k=0,SUM=0,zeros=0,L=0,path=[];for(let t=d;t>0;t--){const a=rows[t-1],p=a[k],q=a[k+1];if(p===q)throw Error('non-hot');
   SUM+=Math.min(p,q);zeros+=+(Math.min(p,q)===0);path.push(p>q?'L':'R');if(p>q)L++;else k++;
  }
  if(raw[k]-SUM!==rows[d][0])throw Error("telescoping");let a=raw.slice();a[k]-=2;for(let t=0;t<d;t++)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));let alt=a[0];r.push({b,d,w,out:rows[d][0],alt,gap:raw[k],source:lo+k,from:P[lo+k],to:P[lo+k+1],SUM,zeros,L,path:path.join("")});
 }
 return r;
}
const x=trace();
if(x.some(z=>z.source!==5417984||z.gap!==90)||x.map(z=>z.alt).join()!=="0,0,1,0,4,2")throw Error(JSON.stringify(x));
console.log(x);
```
