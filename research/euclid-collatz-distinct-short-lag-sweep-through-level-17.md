# Endpoint-adjacent but distinct slips: exact sweep through anchor level 17

The [two-sided lag fence](https://github.com/eliottcassidy2000/math/blob/17035a1c0f149c1bdf7106d6d984ca898722a43f/research/euclid-collatz-distinct-slip-lag-fence.md) forces a pair separated by 1–5 steps to use the appropriate extreme coarse phase in the shortest rotating-grid candidate. The two events are still *distinct*. Enumerating the at most 64 named parity words on each endpoint-adjacent segment lets us test the actual grid cells on every step, including the zero-slack tight cells. This is a finite test under the shortest-cycle source constraints, not a proof that a cycle contains such a short lag.

**Construction.** Write predecessors as a_j=s_j−1. On the first endpoint, before the early coarse slip, a_j=l q_j. At the other endpoint, choose level l at the source of the closing coarse slip; the three predecessors there are l q_j+h_j−(0,1,1)_j. To transport back h steps to the preceding medium slip, use the parity word with O odds before the closing step. The early predecessors are (l−O)q_j+(h+1)h_j−(0,0,1)_j: the medium slip between the two starts adds back one to its predecessor. Starting from those named triples, advance by q_j e−h_j−delta_j at each step, with precisely the two desired unit slips.

At each time t use X_t=(A_t X+B_t)/2^t. The exact lower and upper cut bounds both pull back by an integer floor in X with the lower still strict and the upper inclusive. A prescribed parity word is exactly one residue modulo 2^(h+1) in x. Intersect that residue with the pulled-back bounds and enumerate only the resulting progression. Then use ordinary exact 12-step affine jumps to find a step below D=2^71; a block-end hit is sufficient.

There are no locally eligible labels at anchor levels 0–3. Level 4 already has two possible inputs (both near the closing endpoint, lags 4 and 5), which is earlier than the coincidence cutoff level 6. Selected exact counts and descent bounds:

| Marked anchor level | Labels across both endpoints and five lags | Step bound |
|---:|---:|---:|
| 4 | 2 | 336 |
| 5 | 5 | 336 |
| 6 | 28 | 336 |
| 10 | 2,356 | 300 |
| 14 | 191,580 | 336 |
| 15 | 574,739 | 408 |
| 16 | 1,724,227 | 492 |
| 17 | 5,172,691 | 504 |

Every candidate in these finite ranges descends. None was already below D at its first marked event. This is a different search from a sweep at coincident phases: higher anchor levels, all larger lags, and constraints coupling these events to the third slip remain open.

The cut evaluator below follows [Heraclitus, six-cell replay](https://github.com/eliottcassidy2000/math/blob/5ab932e8aa9471585aa199b3d4a3c22b46a38193/research/heraclitus-collatz-tight-grid-coincidence-seams-through-level-20.md). Output order is five early endpoint lags then five closing endpoint lags, then total, count already below D, and step bound.

```js
const rows=(()=>{
const C=2n**240n,F=2n**125n,W=2n**52n;
const q=[217976794617n,1411629234715n,2605281674813n],h=[137528045312n,890638885193n,1643749725074n];
const seed=[1766847064787289313716944447676628225080522413450415828570008717337444372n,1766847064779759393126774879283610802103658955537308274307072049129123079n,1766847064779129385258593127786162938468751752412763220316174582181123168n];
const p=seed.map(s=>{let z=[s];for(let i=1;i<45;i++)z.push(z[i-1]**2n/C);return z});
function cut(i,a){if(a<0n)throw Error("negative cut");let j=a%q[i],u=j%8192n,d=j-u,M=C;
 for(let k=0;d;d>>=1n,k++)if(d&1n)M=M*p[i][k]/C;
 let sum=0n,z=1n;for(let k=0n;k<=3n;k++){sum+=(F*M/C)*z;M=M*(seed[i]-C)/C;z=z*(u-k)/(k+1n)}
 return 3n**(a/q[i])*sum;
}

const fd=(a,b)=>a<0n?(a+1n)/b-1n:a/b;
function tightLag(l,h,late){
 let n=0n,k=0, first=null,maxn=0n;
 for(let seed=0;seed<1<<(h+1);seed++){
  let x=seed, w=[], odd=0n;for(let t=0;t<=h;t++){let e=x%2;w.push(e);x=e?(3*x+1)/2:x/2;if(t<h)odd+=BigInt(e)}
  let a=q.map((v,i)=>!late?l*v:(l-odd)*v+BigInt(h+1)*[137528045312n,890638885193n,1643749725074n][i]);
  if(late)a[2]-=1n;
  let A=1n,B=0n,den=1n,L=0n,U=null;
  for(let t=0;t<=h+1;t++){
    if(a.some(z=>z<0n)){U=0n;break}
    for(let i=0;i<3;i++){let lo=fd(den*cut(i,a[i])-W*B,W*A),hi=fd(den*cut(i,a[i]+1n)-W*B,W*A);if(lo>L)L=lo;if(U===null||hi<U)U=hi}
    if(t===h+1)break;
    let g=w[t]?3n:1n;A*=g;B=(B+den)*g;den*=2n;
    for(let i=0;i<3;i++)a[i]+=q[i]*BigInt(w[t])-[137528045312n,890638885193n,1643749725074n][i]-BigInt((!late&&t===0&&i===0)||(!late&&t===h&&i===1)||(late&&t===0&&i===1)||(late&&t===h&&i===0));
  }
  let res=4n*BigInt(seed)+1n,mod=4n*(1n<<BigInt(h+1)),min=L+1n+((res-(L+1n)%mod+mod)%mod);
  if(min<=U){const a=1n+(U-min)/mod; sweep((min-1n)/4n,mod/4n,a);n+=a;k++;if(maxn<a)maxn=a;if(first===null)first=[seed,String((min-1n)/4n)];}
 }
 return [String(n),k,first,String(maxn)];
}

const D=1n<<71n,aa=[],bb=[];
for(let j=0n;j<4096n;j++){let x=j,k=1n;for(let t=0;t<12;t++)if(x&1n){x=(3n*x+1n)>>1n;k*=3n}else x>>=1n;aa.push(k);bb.push(x)}
let max=0, total=0n,below=0n;
function sweep(first,skip,count){for(let j=0n,x=first;j<count;j++,x+=skip){
 total++;let y=x,k=0;if(y<D)below++;
 while(y>=D&&k<4096){let z=Number(y&4095n);y=aa[z]*(y>>12n)+bb[z];k+=12}if(y>=D)throw Error(x);max=Math.max(max,k)
}}
let results=[];
for(let l=0n;l<=17n;l++){max=0;total=0n;below=0n;let row=[];for(let s of [false,true])for(let h=1;h<=5;h++)row.push(tightLag(l,h,s)[0]);results.push([String(l),row,String(total),String(below),max]);}
console.log(results);
})();
```
