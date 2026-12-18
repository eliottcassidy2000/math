# Two mandatory integer products and the first unsigned height still collide on actual primes

For a width-M half-gap word h=(h_0,...,h_(M−1)) in physical order, let x_j be the parity of h_(M−1−j). Thus the small-factor indexing runs right to left. Read the two full-guard products P_c=∏_(x_j=1)(4j+c), c=2,4, and also the first unsigned left-edge height H_1=|h_1−h_0|. This extends the [abstract full-guard collision](https://github.com/eliottcassidy2000/math/blob/e8847c7d129d9f3cb0c5506662ddca5158661ffd/research/gilbreath-mandatory-address-first-unsigned-boundary-collision.md) to actual consecutive-prime windows.

## Exact witness

Both windows contain 29 consecutive primes, including the endpoints. Here each entry in the word is half the corresponding actual gap.

```
5208407 .. 5208859:
7,6,12,8,3,1,20,1,3,11,4,5,7,17,21,7,5,3,6,13,6,6,14,10,5,6,4,15
11009267 .. 11009783:
13,14,15,4,9,11,4,3,8,9,27,13,3,3,2,10,5,13,6,8,1,5,6,1,2,36,6,21
```

Their two exact integer products and first height agree:
```
P_2 =   519128265782493168721920000
P_4 =  1869251960086793706641817600
H_1 = 1
```

Yet their unsigned left edges at depths 1,2,3 are (1,5,3) and (1,0,10). In particular the next height cannot be inferred even as a unit/nonunit answer. This uses the first height of the **integer** difference triangle, not the first height of the parity triangle. The top heights 7 and 13 are not equal, so an extra read of the initial half-gap is not ruled out by this example. Nor is the example anchored at prime 2.

The noncommon supports, in the increasing-factor indexing, are A={3,8,12,13,19} and B={4,6,7,17,25}. The common ones multiply the corresponding products by the same factors. This is the exact relation underlying the [older width-26 valuation collision](https://github.com/eliottcassidy2000/math/blob/8f1582b3d0ca052326b93685ca01f68cdf3d4f72/research/ramanujan-gilbreath-four-address-valuation-cutoff-and-forty-bit-bank.md). Windows were found by looking for opposite patterns on A∪B and hashing the rest of the mask with H_1. The replay independently tests every integer between each pair of endpoints for primality, so it does not depend on the hash search. The exact absolute differences use the half-gap normalization of the usual [Odlyzko iterated-difference array](https://paperzz.com/doc/9341473/consecutive-primes---american-mathematical-society).

## Sharp width for the abstract parity-plus-XOR reading

If by the additional reading one means |x_(M−1)−x_(M−2)|, as obtained when half-gaps are affine lifts of binary bits, width 28 is exact for full guards. This particular XOR is a read of the physical large-index end. The only two-product collision up to width 27 has difference support A∪B, up to swapping its sign and adding the same ones to both masks off that support. It changes exactly one of the two tested bits at widths 26 and 27, so the unsigned XOR distinguishes it. Width 28 puts both tested sites outside A∪B and the reading agrees. If the small-index end is the physical end instead, the old relation already avoids both initial bits at width 26. The abstract cutoff at 28 is also a lower bound for the actual first-height reading in the specified large-index order: equal integer first heights imply equal parities of those heights. The actual witness shows the bound is attained.

For the finite census, reduce the prime-valuation matrix modulo 1009. Every integer collision therefore lies in the modular kernel; exhaustive ternary free-coordinate reconstruction, followed by exact integer product checks, yields no relations at width 25 and exactly one sign-pair at widths 26 and 27. Lower widths embed into width 25 for the two products. At width 28 the displayed relation extends by zeros. This argument addresses fixed full guards, not a universal 28-bit lower bound on all possible guards.

## Arbitrary guards and a fixed leading collar

For an independent statement, the [all-guards entropy obstruction](https://github.com/eliottcassidy2000/math/blob/2334c0beda2eafe5f505c7cce6974f3830e4b4ab/research/gilbreath-four-distinct-address-entropy-ceiling-150.md#conditioning-on-the-2-adic-valuation-lowers-the-ceiling-to-144) restricts the input to a submask of low sites at width 144 and proves that the two guarded rows are never jointly injective there. For any width at least 146, keep the two largest sites frozen. The same submask and factors embed unchanged, so adding their first XOR cannot rescue any choice of the two guards. More generally, freezing r+1 leading bits gives an all-guards abstract collision after all binary boundary heights through depth r, at width 145+r. This also applies to affine half-gap lifts of that binary mask, not to an arbitrary collection of actual prime windows. A redesigned bank that drops either tested address has not been ruled out by this argument.

The [earlier valuation-triangle alias](https://github.com/eliottcassidy2000/math/commit/c1beb6091f4391799a38c875928a3cc2872f094c) preserves different information: the full valuation triangle and selected exact top entries, not these two multiplicative parity reads. The [observation and gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) frames the next step cleanly: the two product reports compress the phase mask; a single unsigned height measures one physical position, not all the integer parents needed for recurrence. Neither collision implies a failure of the genuine leading Gilbreath wall.

## Exact replay

```js
const rows=[[5208407,5208859,[7,6,12,8,3,1,20,1,3,11,4,5,7,17,21,7,5,3,6,13,6,6,14,10,5,6,4,15]],[11009267,11009783,[13,14,15,4,9,11,4,3,8,9,27,13,3,3,2,10,5,13,6,8,1,5,6,1,2,36,6,21]]];
const isp=n=>{if(n<2)return false;for(let k=2;k*k<=n;k++)if(n%k===0)return false;return true;};
const d=x=>x.slice(1).map((v,j)=>Math.abs(v-x[j]));
const prod=(a,c)=>a.reduce((v,j)=>v*BigInt(4*j+c),1n);
const res=rows.map(([lo,hi,g])=>{
 let last=lo;const P=[lo];if(!isp(lo))throw Error('left endpoint');
 for(const h of g){last+=2*h;P.push(last);}
 if(last!==hi)throw Error('right endpoint');
 const Q=Array.from({length:hi-lo+1},(_,i)=>lo+i).filter(isp);
 if(P.join()!==Q.join())throw Error('not consecutive');
 const A=g.flatMap((h,i)=>h%2?[g.length-1-i]:[]);
 return [[2,4].map(c=>prod(A,c).toString()),d(g)[0],d(d(g))[0]];
});
if(JSON.stringify(res)!==JSON.stringify([
 [['519128265782493168721920000','1869251960086793706641817600'],1,5],
 [['519128265782493168721920000','1869251960086793706641817600'],1,0]
]))throw Error('actual prime collision');
function solve(M,G=[]){
 const P=1009,z=x=>(x%P+P)%P,inv=[0,1],Q=new Map();
 for(let j=2;j<P;j++)inv[j]=P-(Math.floor(P/j)*inv[P%j])%P;
 for(let j=0;j<M;j++)for(let c of [2,4]){if(G.some(([a,b])=>a===c&&b===j))continue;let n=4*j+c;
 for(let p=2;p<=n;p++)if(n%p===0){let k=c+':'+p;if(!Q.has(k))Q.set(k,Array(M).fill(0));while(n%p===0){Q.get(k)[j]++;n/=p;}}}
 const R=[...Q.values()],pv=[],free=[]; let r=0;
 for(let j=0;j<M;j++){let k=r;while(k<R.length&&!R[k][j])k++;if(k===R.length){free.push(j);continue;}
 [R[k],R[r]]=[R[r],R[k]];let u=inv[R[r][j]];R[r]=R[r].map(v=>z(v*u));
 for(let i=0;i<R.length;i++)if(i!==r&&R[i][j]){let w=R[i][j];R[i]=R[i].map((v,l)=>z(v-w*R[r][l]));}
 pv.push(j);r++;
 }
 if(free.length>13)return {free:free.length};
 const out=[],x=Array(M).fill(0),D=pv.map((j,h)=>free.map(k=>R[h][k]));
 function go(i){if(i<free.length){for(let a of [-1,0,1]){x[free[i]]=a;go(i+1);}return;}
 if(!free.some(j=>x[j]))return;for(let h=0;h<pv.length;h++){const a=z(-D[h].reduce((v,w,k)=>v+w*x[free[k]],0));if(a>1&&a!==1008)return;x[pv[h]]=a===1008?-1:a;}
 if(x.find(a=>a)!==1)return;const A=[],B=[];for(let j=0;j<M;j++){if(x[j]===1)A.push(j);if(x[j]===-1)B.push(j);}
 const prod=(c,a)=>a.reduce((v,j)=>v*BigInt(4*j+c),1n);
 if(![2,4].every(c=>prod(c,A)===prod(c,B)))throw Error("not exact");
 out.push({A,B,firstEqual:!!x[M-1]===!!x[M-2],lowEqual:!!x[0]===!!x[1]}); }
 go(0);return {free:free.length,out};
}
const R=[25,26,27,28].map(m=>solve(m));
if(R.map(x=>x.free).join()!=='2,3,3,4' ||
   R.map(x=>x.out.length).join()!=='0,1,1,1' ||
   R.map(x=>x.out.filter(y=>y.firstEqual).length).join()!=='0,0,0,1')
  throw Error('first-height frontier');
```

AI-assisted proof and calculation.
