# Amplifying a zero-flat pure interaction by one marked gate

The [Shannon run criterion](https://github.com/eliottcassidy2000/math/blob/00adc4548fe96a58fd670df7d9658187898d9b64/research/gilbreath_all_order_pure_gate_carries_20261214.md#shorter-construction-depth-2r-with-an-exact-run-criterion) translates the top-bit AND of \(r\) comparison signs into \(r+1\) nonzero, nonnegative two-rail increments. Write \(c(x,y)=v_2\binom{x+y}{x}\), the number of binary carries. Each individual increment needs \(c=0\). Every consecutive run of length \(2\le l\le r\) needs \(c\ge l\). The flat term vanishes precisely when the same condition holds for the whole length-\(r+1\) run. These restrictions are for one even source of weight 2 and other signs flat. They do not require the source to be prime-realizable.

**Extension lemma.** If a zero-flat seed of depth \(N\) begins with an increment of odd total length, it extends from \(r\) to \(r+1\) gates at depth \(2N+2\), again with odd first length. Double all increments, add one unit on the second rail to the old first increment, and prepend \((1,0)\).

To verify this, the new first increment is odd as a binomial and every run avoiding it has exactly the old carry count, because at most one low bit was inserted across both rails. Such runs include the whole old run, so zero-flatness is essential. A run beginning with the new segment and of length at least three gains at least one carry over its old counterpart: both new low bits are one, and an incoming carry cannot decrease any of the subsequent carry indicators. The run of length two also has two carries, because the original first increment has a one in at least one low rail bit. The full new run gets the same gain. This exhausts all runs and proves the lemma.

The order-five zero-flat seed
\[
 (0,1),(6,1),(25,0),(0,17),(4,11),(0,1)
\]
has depth 66, begins at odd length, and meets the run test below. Therefore for every \(r\ge5\), a zero-flat pure \(r\)-way interaction exists at depth
\[
 68\cdot 2^{r-5}-2=\frac{17}{16}\,2^{r+1}-2 .
\]
The depth is within a factor \(17/16\) of the elementary lower bound \(2^{r+1}\), improving the previous general construction of depth \(3\cdot2^r-2\) in this single-source model. An order-five seed at the lower bound 64 exists but this particular seed starts with an even length, so the extension lemma cannot start there.

## Finite exact minima

Enumerating compositions into odd-binomial lattice increments gives:

| order | reference-subtracted minimum | zero-flat minimum |
|---|---:|---:|
| 1 | 2 | 4 |
| 2 | 5 | 10 |
| 3 | 13 | 22 |
| 4 | 25 | 34 |
| 5 | 42 | 64 |

The depth-13 reference-subtracted result reproduces [Ramanujan's independent cubic check](https://github.com/eliottcassidy2000/math/blob/836c55c92f3da2a281132bf8235070ee2cf53772/research/ramanujan_gilbreath_mod32_pure_cubic_and_three_layer_cut.md). The search tries increasing depth from the proved lower bounds. At each step it tries all positive lengths allowing at least one unit per future segment; every odd-binomial split of length \(m\) is generated as \(x\) a submask of \(m\), \(y=m-x\). Swapping rails lets the first split satisfy \(x\le y\). Appending a segment tests all newly completed runs. The only extra pruning demands that the first \(r\)-segment run reach depth \(2^r\), which is necessary to have \(r\) carries. The verifier also evaluates the order-four depth-25 and order-five depth-64 cones directly and checks the amplified seeds through order twelve. These are exact small-order minima, not a formula for the unrestricted minimum at large order.

The [July figurate run-truncation code](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/04-computation/figurate_two_axes_macmini_S109.py) suggests indexing omitted terms by contiguous runs; the [June Beatty–Pell address ledger](https://github.com/eliottcassidy2000/math/blob/57d1d8e6b6ef1501bc5a09d23d9e41095c846e8a/07-reflections/beatty-pell-crossover-word-and-lrc-address-ledgers.md) separates carry and position; the [October Collatz/Farey address theorem](https://github.com/eliottcassidy2000/math/blob/cf47d8595837f9cac21c6f95ce05f09ea11e3d80/01-canon/theorems/THM-4714-collatz-parity-numbers-are-mandelbrot-external-angles-and-minkowski-farey-addresses.md) separates the image of a binary word from arithmetic realization. Here extending the address by one gate preserves a specified response bit but does not construct a common Collatz endpoint, actual prime tape, or arithmetic descent.

## Replay

```js
function search(r,N,zero=false){
 const C=Array.from({length:N+1},(_,x)=>Array.from({length:N+1-x},(_,y)=>{let a=x,b=y,c=0,v=0;while(a||b){c=((a&1)+(b&1)+c)>=2?1:0;v+=c;a>>=1;b>>=1;}return v;}));
 const X=[0],Y=[0]; let nodes=0;
 function go(j){
   nodes++;const u=X[j],v=Y[j],t=u+v;
   if(j===r+1)return (!zero||C[u][v]>=r+1)&&[X.slice(1).map((x,i)=>[x-X[i],Y[i+1]-Y[i]]),nodes];
   const top=j===r?N-t:N-t-(r-j);
   const low=j===r?top:Math.max(1,r>=2&&j===r-1?(1<<r)-t:1);
   for(let sum=low;sum<=top;sum++)for(let x=sum;;x=(x-1)&sum){
     const y=sum-x;
     if(j>0||x<=y){
       let p=u+x,q=v+y,ok=true;
       for(let l=2;l<=r&&l<=j+1;l++)if(C[p-X[j+1-l]][q-Y[j+1-l]]<l){ok=false;break;}
       if(ok){X.push(p);Y.push(q);const f=go(j+1);if(f)return f;X.pop();Y.pop();}
     }
     if(!x)break;
   }
   return false;
 }
 return go(0)||[null,nodes];
}
for(let r=1;r<=5;r++)for(const z of [false,true]){
 let nodes=0;
 for(let n=Math.max(r+1,z?1<<(r+1):r>1?(1<<r)+1:2);n<=3*(1<<r)-2;n++){
   const [w,k]=search(r,n,z);nodes+=k;
   if(w){console.log({r,zero:z,n,w,nodes});break;}
 }
}
const seed5=[[0,4],[12,0],[3,24],[0,3],[6,0],[8,4]];
function carry(x,y){let v=0,k=0;while(x||y){k=((x%2+y%2+k)>=2)?1:0;v+=k;x=Math.floor(x/2);y=Math.floor(y/2);}return v;}
let w=[[0,1],[6,1],[25,0],[0,17],[4,11],[0,1]];for(let r=5;r<=12;r++){
 for(let l=0;l<w.length;l++){let x=0,y=0;for(let u=l;u<w.length;u++){x+=w[u][0];y+=w[u][1];const k=u-l+1;if(k===1?carry(x,y)!==0:carry(x,y)<k)throw Error("construction");}}
 if(w.flat().reduce((a,b)=>a+b)!==68*2**(r-5)-2)throw Error("depth");
 w=[[1,0],...w.map(([x,y],i)=>[2*x,2*y+(i===0?1:0)])];
}
for(const [r,w] of [[4,[[0,1],[3,0],[4,9],[0,5],[2,1]]],[5,seed5]]){
 let a=0,i=0;const marks=[];for(const [x,y] of w){a+=x+y;i+=x;marks.push([a,i]);}marks.pop();
 const M=2**(r+2),values=[];
 for(let m=0;m<1<<r;m++){
   let row=Array(a+1).fill(0);row[i]=2;
   for(let d=a-1;d>=0;d--){const h=marks.findIndex(v=>v[0]===d);row=row.slice(0,-1).map((v,j)=>((v+row[j+1])*(h>=0&&(m&(1<<h))&&j===marks[h][1]?-1:1)+M)%M);}
   values.push(row[0]);
 }
 if(values.slice(0,-1).some(x=>x!==values[0])||(values.at(-1)-values[0]+M)%M!==M/2)throw Error("direct cone");
}

```
