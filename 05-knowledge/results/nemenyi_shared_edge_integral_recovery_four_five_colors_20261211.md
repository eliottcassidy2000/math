# A four-color twist reads every channel but creates a factor of sixteen

The [all-field triple-read rank calculation](https://github.com/eliottcassidy2000/math/blob/aff6c219d571470c7d2f3b03a82ca49e848d44ee/05-knowledge/results/nemenyi_shared_edge_exact_triple_read_rank_all_fields_20261211.md) leaves an integral question at its exceptional small fields. Here are the complete depth-three Smith profiles for q=4 and 5, on the same shared-edge bank a=x+y+z, b=x+βy+w. The histogram is arbitrary on the q⁴ states and every triple of the six named forms is read.

| Field size, slope | Unit factors | Nonunit factors (order : count) | Free rank |
|---|---:|---|---:|
| 4, aligned | 211 | 2:30, 4:9 | 6 |
| 4, twisted (either slope) | 223 | 2:22, 4:10, 16:1 | 0 |
| 5, aligned | 543 | 5:54, 25:12 | 16 |
| 5, slope 2 or 3 | 558 | 5:62, 25:5 | 0 |
| 5, sign reversal | 558 | 5:57, 25:2 | 8 |

Thus in four colors, rational recovery improves from 250 to 256 dimensions, and the number of nonunit factors falls, yet the largest integral obstruction jumps from 4 to 16. There is *no* factor 8 in that repaired four-color quotient. Five colors give a different outcome: the two slopes that fully recover rationally still need denominator 25. Both behaviors are distinct from the [ternary twist](https://github.com/eliottcassidy2000/math/blob/d9059e09657b95002b00ac3c7e1ac0278ebee5ce/05-knowledge/results/hardy_ternary_shared_edge_sign_changes_smith_20261211.md), which reduces its largest factor from 9 to 3.

Frobenius exchanges the two nontrivial slopes over F₄. Over F₅, interchange x and y, and rescale the second apex and its private coordinate to see that β and β⁻¹ have identical integer incidence matrices up to row and column permutation. This also explains the equality at slopes 2 and 3.

## Exact proof of the finite profiles

There is no prime-to-characteristic torsion. Adjoin a primitive pth root of unity and invert the characteristic p. Fourier transform is then invertible on the additive state space. The rows over any given triple span a coordinate subspace, and the sum over triples is again a coordinate subspace, so the quotient is free. This base change is faithfully flat. It remains to count p-primary pivots.

Build the complete read matrix, discarding duplicate rows only. Work modulo 128 for q=4 and modulo 625 for q=5. Take a nonzero pivot of smallest valuation in the residual block. Its unit part is invertible modulo the reduced modulus; row subtraction clears below and column subtraction would clear to the right without altering the residual block. Thus valuation pivoting certifies all invariant factors whose valuations lie below the modulus exponent. In each case the number of detected pivots equals the independently proved rational rank, so none can be hidden at or above the modulus exponent.

The replay also constructs an actual denominator-16 witness for q=4, β=2. Put one unit in the last pivot column and solve the other triangular congruences mod 16 in reverse. Undo the column permutations. Dividing the resulting nonnegative integer numerator by 16 gives all 896 distinct read rows integral, but the histogram has denominator 16. This directly shows a reconstruction obstruction rather than only a rank or determinant difference.

```js
function profile(q,b,depth){
 const p=q===4?2:q,k=q**4,Q=p**(q===4?7:4);
 const add=(a,b)=>q===4?a^b:(a+b)%q;
 const prod=(a,b)=>{
  if(q!==4)return a*b%q;
  let r=0;
  while(b){if(b&1)r^=a; b>>=1;a<<=1;if(a&4)a^=7;}
  return r;
 };
 const V=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,0],[1,b,0,1]];
 const states=Array.from({length:k},(_,n)=>Array.from({length:4},(_,j)=>Math.floor(n/q**j)%q));
 const dots=V.map(v=>states.map(x=>v.reduce((z,y,i)=>add(z,prod(y,x[i])),0)));
 const A=[], seen=new Set, fibers=[], cols=Array.from({length:k},(_,i)=>i);
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let l=j+1;l<6;l++){
  const dict=Array.from({length:q**3},()=>[]);
  for(let a=0;a<k;a++)dict[dots[i][a]+q*dots[j][a]+q*q*dots[l][a]].push(a);
  for(const f of dict){const key=f.join(",");if(!f.length||seen.has(key))continue;seen.add(key);fibers.push(f);
   const row=new Uint16Array(k);for(const c of f)row[c]=1;A.push(row);}
 }
 const h=[];let i=0;
 while(i<k){
  let rr=-1,cc=-1,w=Q;
  outer:for(let r=i;r<A.length;r++)for(let c=i;c<k;c++){
   const x=A[r][c];if(!x)continue;let d=1;while(x%(p*d)===0)d*=p;
   if(d<w){[w,rr,cc]=[d,r,c];if(d===1)break outer;}
  }
  if(rr<0)break;
  [A[i],A[rr]]=[A[rr],A[i]];
  if(i!==cc){[cols[i],cols[cc]]=[cols[cc],cols[i]];for(const row of A){const x=row[i];row[i]=row[cc];row[cc]=x;}}
  const R=A[i], q0=Q/w, u=R[i]/w;let v=1;while(u*v%q0!==1)v++;
  for(let r=i+1;r<A.length;r++){
   const S=A[r], a=(S[i]/w*v)%q0;if(!a)continue;
   for(let c=i+1;c<k;c++)if(R[c])S[c]=(S[c]+(Q-a*R[c]%Q))%Q;
   S[i]=0;
  }
  h[Math.round(Math.log(w)/Math.log(p))]=(h[Math.round(Math.log(w)/Math.log(p))]||0)+1;
  i++;
 }
 let witness;
 if(q===4&&b===2){
  const v=new Uint8Array(k), out=new Uint8Array(k);
  v[k-1]=1;
  for(let j=k-2;j>=0;j--){
   const row=A[j]; let n=0;for(let c=j+1;c<k;c++)n+=row[c]*v[c];
   let x=0;while(x<16&&(n+row[j]*x)%16)x++;
   if(x===16)throw Error("witness lift");
   v[j]=x;
  }
  for(let j=0;j<k;j++)out[cols[j]]=v[j];
  if(!out.some(x=>x%2)||fibers.some(f=>f.reduce((s,j)=>s+out[j],0)%16))throw Error("witness");
  witness=Array.from(out,x=>x.toString(16)).join("");
 }
 return {q,b,rows:A.length,profile:h,free:k-i,witness};
}
const tests=[[4,1,[211,30,9],6],[4,2,[223,22,10,0,1],0],
             [5,1,[543,54,12],16],[5,2,[558,62,5],0],[5,4,[558,57,2],8]];
for(const [q,b,expect,free] of tests){
 const r=profile(q,b,3);
 if(r.free!==free||r.profile.length!==expect.length||
    expect.some((x,i)=>x!==(r.profile[i]||0)))throw Error(JSON.stringify(r));
 console.log(r);
}
```

Archive draws: [the Bézout switch](https://github.com/eliottcassidy2000/math/commit/6b1976279edd6d92ee7571a117a3a2ef38305fb2) treats an invisible mark separately from a successful output; the [sparser cyclotomic clock](https://github.com/eliottcassidy2000/math/commit/15c5eb7fd47a2b5a0483c90792ec5a6ace427ec3) keeps valuation and rank distinct; [the toothpick fractal](https://github.com/eliottcassidy2000/math/commit/e4a5f86d363681e49bbc0bcec921c9142142003b) is a reminder to compare a composed shape with its local copies.
