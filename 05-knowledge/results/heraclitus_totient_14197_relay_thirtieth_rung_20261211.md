# The merged 14197 inverse-totient branch reaches the thirtieth rung

In the [merged 14197 chart](kaczynski_totient_eleventh_frontier_merge_promote_14197_20261211.md), keep 2029 and 42589 high and freeze their exact powers, keep the other old simple terminals at most simple as in that branch, and keep 7155289 at most simple. This branch satisfies all five retention inequalities through **\(v_3(D)=30\)**, where \(D\) is the odd target before freezing 2029 and 42589. Moreover the piece where 487 is at most simple has **no \(v_3(D)\) restriction**. Neither claim is an audit of the whole frontier.

The [earlier cap-ten extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796959343965649) used 97 as a new simple terminal. The alternative is to replace 97 by a sequence of donors, one at a time. Each handles the current best chart as long as it is at most simple. If it is high, freeze the exact power in the external base and move to the next chart. The frozen donor already pays its 3-adic predecessor debit, and the next donor does not need any of its coordinates. There is never a chart with two of the new primes variable simultaneously.

## Partition and exact bounds

Retain the absorbers \((3,7,43,1033,13,19,14197)\) and the simple terminals \((37,109,229,547,3613,883,7155289)\) in each chart. Freeze all primes outside the current chart, including any earlier high donors and all later donor powers. At the first donor which is not high, pool its absent and once-present cases. Earlier donors remain high and fixed, and later ones are unrestricted but fixed during the comparison. This partitions the actual odd roots; the partition depends on prime exponents, not on the dyadic grade being compared. The absent Fermat prefix remains absent or grows under division of the odd target. The base proof shows how to sum over free higher Fermat switches and over these frozen pieces.

After the two original high primes have spent \(1+2=3\) factors of 3, the initial residual cap for the thirtieth rung is 27. The following row counts are for the stated cap and account for saturation in every other coordinate. In each row of the table every one of the five masks passed.

| Current simple donor | Factorization of predecessor | Tested cap | Rows |
|---:|:---|---:|---:|
| 487 | \(2\cdot3^5\) | 27 | 90,720 |
| 163 | \(2\cdot3^4\) | 22 | 74,520 |
| 379 | \(2\cdot3^3\cdot7\) | 18 | 68,400 |
| 127 | \(2\cdot3^2\cdot7\) | 15 | 57,600 |
| 73 | \(8\cdot3^2\) | 13 | 45,360 |
| 757 | \(4\cdot3^3\cdot7\) | 11 | 43,200 |
| none | all six donors high and frozen | 9 | 32,400 |

The cap transitions follow the listed debits, with final cap \(11-3=8\), already covered by the cap-nine no-donor chart. These six primes are outside both the absorber list and the old chart. Freezing a power of a donor spends exactly the listed number at 3, since none of the donors is 3. This remains true even if other frozen outside primes spend additional factors of 3.

In the 487 chart the sum of the 3-adic predecessor debits over *all* selectable primes is 24. Once the 3-coordinate exceeds 24, every permissible subset attaches a positive excess in the 3-absorber and therefore includes 3. For any larger 3-coordinate the subsets and dyadic grades are identical to the row at 25: only the forced exponent of 3 changes. This is why the cap-27 certificate for the first chart proves the unrestricted claim, including whenever later donors are high but fixed in the external base. The same saturation argument applies in the other absorbers using one plus the sum of predecessor debits in that coordinate.

## Exact replay

Uses the signed-box tabulation from the merged branch, with a fresh set of terminal lists and caps. Every potential root corresponds to one selected-prime subset with uniquely determined absorber excesses. An unselected absorber must have excess zero; its singleton coordinate restriction is written with its positive and negative difference, then reversed by the prefix sums. This gives the exact grade histogram used in the signed test.

~~~js
function audit(term, lim, abs=[3,7,43,1033,13,19]) {
 const items=[...abs,...term], n=abs.length;
 const M=Array.from({length:5},(_,j)=>[j,Array.from({length:1<<j},(_,i)=>2*i)]);
 const cap=abs.map(()=>1), rows=[];let G=0;
 for(const p of items){let r=p-1,g=0;while(r%2===0){r/=2;g++;}const d=abs.map(q=>{let v=0;while(r%q===0){r/=q;v++}return v});if(r!==1)throw Error("bad support "+p);d.forEach((v,i)=>cap[i]+=v);rows.push([g,d]);G+=g;}
 cap[0]=lim;
 const stride=[];let N=1;for(const q of cap){stride.push(N);N*=q+1;}if(N>1e6) throw Error('unexpected profile count');
 const a=Array.from({length:G+1},()=>new Int32Array(N));
 for(let f=0;f<2**items.length;f++){
   const d=abs.map(()=>0);let g=0;for(let j=0;j<items.length;j++)if(f>>j&1){g+=rows[j][0];rows[j][1].forEach((v,i)=>d[i]+=v);}
   if(d[0]>lim)continue;
   const loc=d.reduce((s,v,j)=>s+v*stride[j],0), out=a[g];
   function write(j,i,sg){if(j===n){out[i]+=sg;return;}write(j+1,i,sg);if(!(f>>j&1)&&d[j]<cap[j])write(j+1,i+stride[j],-sg);}
   write(0,loc,1);
 }
 for(const v of a)for(let j=0;j<n;j++){const s=stride[j],b=s*(cap[j]+1);for(let t=0;t<N;t+=b)for(let i=t+s;i<t+b;i++)v[i]+=v[i-s];}
 let bad=0;const v=new Int32Array(G+32);
 for(let i=0;i<N;i++){
   let js=[]; for(const [j,Q] of M){v.fill(0);for(let h=0;h<=G;h++)if(a[h][i])for(const t of Q)v[h+t]+=a[h][i];
     let sm=0,hi=0;for(let g=0;g<v.length;g++){sm+=v[g];const z=sm+v[g];if(z*((2<<j)+1)<hi*(2<<j)){js.push(j);break;}if(z>hi)hi=z;}
   }
   if(js.length)bad++;
 }
 return [bad,N];}

const A=[3,7,43,1033,13,19,14197], T=[37,109,229,547,3613,883,7155289];
const ladder=[[487,5,27,90720],[163,4,22,74520],[379,3,18,68400],
              [127,2,15,57600],[73,2,13,45360],[757,3,11,43200],[0,0,9,32400]];
function v3(x){let j=0;while(x%3===0){x/=3;j++;}return j;}
let remaining=27;
for(const [p,debit,cap,count] of ladder){
 if(remaining>cap)throw Error("uncovered residual cap");
 if(p){
   if(v3(p-1)!==debit || A.includes(p) || T.includes(p))throw Error("donor debit or overlap");
   for(let j=2;j*j<=p;j++)if(p%j===0)throw Error("composite donor");
 }
 const [bad,N]=audit(p?[...T,p]:T,cap,A);
 if(bad||N!==count)throw Error("failed chart "+p+" "+bad+" "+N);
 remaining-=debit;
}
if([...A,...T,487].reduce((d,p)=>d+v3(p-1),0)!==24)throw Error("wrong saturation threshold");
~~~
