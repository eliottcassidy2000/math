# Nine marks require sixteen universal fixed pair reads

In the arbitrary weighted-circle model, the exact universal fixed minimum at nine named marks is **16**. A wheel works. This extends the [eight-mark census](./tournament-clock-unrestricted-fixed-pair-banks-rook-test-seven-eight.md) without imposing an anchor.

Every universal graph has minimum degree three. Monotonicity reduces the lower bound to exactly 15 edges. There are three degree sequences up to fixing the high-degree labels. Every edge between degree-three vertices must belong to exactly one triangle: otherwise put the endpoints in one row and the remaining vertices in another. The endpoint neighbor pairs off the edge are either disjoint or identical, so crossing components make valid rook columns with at most two labels in each cell. Each cubic vertex must also meet a higher-degree vertex, since otherwise the subgraph on its three neighbors would have to give every one of them degree one.

For each graph surviving those filters, enumerate one row partition and take crossing-edge connected components as the finest columns. A nontrivial valid rook board exists exactly when there are at least two columns and no cell exceeds capacity two; coarsening these columns cannot repair a capacity violation.

| Labeled degree sequence | Graphs | Pass the cubic filter | Rook-obstructed survivors |
|---|---:|---:|---:|
| 6,3,3,3,3,3,3,3,3 | 119420 | 0 | 0 |
| 5,4,3,3,3,3,3,3,3 | 288435 | 0 | 0 |
| 4,4,4,3,3,3,3,3,3 | 446895 | 6060 | 6060 |

If there is just one noncubic vertex, the same filter requires it to meet all cubic vertices. The remaining graph is 2-regular and the fixed-star test requires a single rim cycle. Thus every universal bank of that degree type is a wheel, at every size with such a degree sequence.

```js
function solve(n, seq){
 const ALL=(1<<n)-1,A=new Uint16Array(n),need=seq.slice();let graphs=0,low=0,amb=0,witness=null,counts={};
 const bits=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
 const get=i=>Math.clz32(i)^31;
 function obstruction(){
    // Partition rows; suppress singleton-column triviality.
    const row=new Uint8Array(n),blocks=new Uint16Array(n);blocks[0]=1;
    function part(v,k){
      if(v===n){
       if(k===1)return false;
       let left=ALL, comps=0;
       while(left){
         let C=0,front=left&-left;
         while(front){
          C|=front;left&=~front;let t=front,V=0;
          while(t){const b=t&-t,tv=get(b);t^=b;V|=A[tv]&~blocks[row[tv]];}front=V&left;
         }
         for(let j=0;j<k;j++){let t=C&blocks[j]; if(t){t&=t-1;if(t&&(t&(t-1)))return false;}}
         comps++;
       }
       return comps>=2;
      }
      const b=1<<v;
      for(let j=0;j<=k;j++){row[v]=j;blocks[j]|=b;if(part(v+1,k+(j===k)))return true;blocks[j]^=b;}
      return false;
    }
    return part(1,1);
 }
 function rec(v){
    if(witness)return;
    if(v===n){
      graphs++;
      for(let i=0;i<n;i++)if(seq[i]===3){
        let anyH=false;for(let j=0;j<n;j++)if(A[i]>>j&1){
          if(seq[j]>3)anyH=true;
          else if(bits(A[i]&A[j])!==1)return;
        }if(!anyH)return;
      }
      low++;if(obstruction()){amb++;return;}
      witness=A.slice().join(",");return;
    }
    const u=need[v],cand=[];
    for(let j=v+1;j<n;j++){if(need[j]<0||need[j]>n-v-1)return;if(need[j])cand.push(j);}
    if(u<0||u>cand.length)return;
    function choose(start,k){
      if(witness)return;
      if(!k){for(let j=v+1;j<n;j++)if(need[j]>n-v-2)return;rec(v+1);return;}
      for(let j=start;j<=cand.length-k;j++){const x=cand[j];need[x]--;A[v]|=1<<x;A[x]|=1<<v;choose(j+1,k-1);A[v]^=1<<x;A[x]^=1<<v;need[x]++;}
    }
    choose(0,u);
 }
 rec(0);return {seq,graphs,low,amb,witness};
}
const result=[[6,3,3,3,3,3,3,3,3],[5,4,3,3,3,3,3,3,3],[4,4,4,3,3,3,3,3,3]].map(d=>solve(9,d));
if(JSON.stringify(result)!=="[{\"seq\":[6,3,3,3,3,3,3,3,3],\"graphs\":119420,\"low\":0,\"amb\":0,\"witness\":null},{\"seq\":[5,4,3,3,3,3,3,3,3],\"graphs\":288435,\"low\":0,\"amb\":0,\"witness\":null},{\"seq\":[4,4,4,3,3,3,3,3,3],\"graphs\":446895,\"low\":6060,\"amb\":6060,\"witness\":null}]")throw Error("unexpected census");
console.log(result);
```
