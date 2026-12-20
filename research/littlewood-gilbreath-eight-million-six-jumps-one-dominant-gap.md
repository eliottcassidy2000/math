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

## The first seven-wheel counterexample has the very same source

[Hadamard's new equal-span seven-test obstruction](https://github.com/eliottcassidy2000/math/blob/b9b31d19d99b9cf8e80703e70d5262caf96e4ca5/research/hadamard-gilbreath-eight-million-row174-seven-wheel-obstruction.md) changes (5,3) to (3,5) at indices 5,417,987–88, **without changing the ancestral 90**. The lone displaced prime mark is 93,685,639 = 5897 × 15887. My replay finds four nonbinary row-174 cells, at indices 5,417,978; 5,417,980; 5,417,982; 5,417,984, with heights 5,6,8,8 replacing 1,0,0,0 respectively. Each selects the **same gap 90** by larger-parent tracing, with tolls 85,84,82,82. That directly links the coarse observation failure to the ancestral spike behind the genuine deadline changes: the inherited bank can leave the spike in place while changing how its toll is paid. Exact reading of just the spike would not repair this obstruction.

A bounded search over paired opposite-toggle edits with both indices in [5,417,860,5,418,110] found twenty endpoint-balanced alternatives accepted by the seven tests, and only this one makes row 174 nonbinary. It is a two-edit result on that window, not a sufficient augmentation for unrestricted linked tapes.

```js

function trace(){
 const N=5418300,L=93700000,S=new Uint8Array((L>>1)+1),P=new Int32Array(N+1);
 let n=0;for(let p=3;p<L&&n<=N;p+=2)if(!S[p>>1]){P[n++]=p;for(let q=p*p;q<L;q+=2*p)S[q>>1]=1}if(n!==N+1)throw Error(n);
 const q=[3,5,7,11,13,61,151],D=174,l=5417860,h=5418110,b=l-D,R=Array.from({length:h+D+2-b},(_,i)=>(P[b+i+1]-P[b+i])/2);
 const d=x=>x<3?0:((x-3)&2)?-2:2;
 function fac(n){let a=[];for(let p=2;p*p<=n;p++)if(n%p===0){a.push(p);while(n%p===0)n/=p;}if(n>1)a.push(n);return a;}
 function row(a){for(let t=0;t<D;t++)a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));return a;}
 const base=row(R),hot=[];let legal=0;for(let i=l;i<=h;i++){let e=d(R[i-b]);if(!e)continue;const facs=new Set();for(let j=i+1;j<=h;j++){let n=P[j]+2*e;if(q.some(p=>n%p===0))break;fac(n).forEach(p=>facs.add(p));if(d(R[j-b])!==-e)continue;
 legal++;let a=R.slice();a[i-b]+=e;a[j-b]-=e;const r=row(a);const H=r.flatMap((x,k)=>x>1&&x!==base[k]?[[b+k,base[k],x]]:[]);
 if(H.length)hot.push({i,j,old:[R[i-b],R[j-b]],f:[...facs].sort((x,y)=>x-y),H});
 }}return {legal,hot};}

const v=trace();if(v.legal!==20||v.hot.length!==1||v.hot[0].f.join()!=="5897,15887")throw Error(JSON.stringify(v));
console.log(v);
```
