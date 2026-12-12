# Count every labeled graph root of a symmetric square-zero target

The [symplectic centralizer count](hadamard_alternating_square_zero_root_fibers_centralizer_20261212.md) extends from alternating targets to all symmetric targets G with G²=0. The new factor is a finite transport count for the diagonal mark. At order six the full histogram is:

| Roots of G | Number of targets |
| --- | --- |
| 0 | 526 |
| 4 | 180 |
| 8 | 30 |
| 12 | 15 |
| 76 | 1 |

Thus the previously invisible nonzero-diagonal targets carry 960 labeled roots, compared with 256 over the alternating targets, even after fixing the square-zero condition.

## Data and unmarked factor

Write d=diag G, U=G+dd^T. In odd dimension use the symplectic complement of c=1; in even dimension use the symplectic form with matrix I+cc^T on the whole space. These are the root-preserving bijections in [odd order](euler_mod2_square_zero_odd_fixed_basis_20261212.md) and [even order](euler_mod2_square_zero_even_two_mark_20261212.md). The required mark is S d=0 in odd order, and S c=d in even order. There is no extra lift multiplicity in these parametrizations.

Write I_U=im U, r=dim I_U, k=dim ker U-r. For each feasible even chain list a_1,...,a_4 for S, namely r=a_3+2a_4 and k=a_1+2a_2+a_3, the unmarked number of roots of this shape is C(k,r)/C(a_1,a_2,a_3,a_4) by Hadamard's symplectic centralizer formula. In the table below abbreviate

    Y=2^r, V=2^(r+k), K=2^(a_1+a_2+a_3+a_4),
    I0=2^(a_3+a_4), P=2^(r+k-a_2).

These are respectively the sizes of I_U, ker U, ker S, ker S intersect I_U, and the preimage of I_U under S restricted to ker U. The last equality follows because just the length-two chains contribute to the induced map on ker U/I_U.

## Multiply by the marked fraction, then sum over shapes

| Mark | Fraction of roots of this shape |
| --- | --- |
| No mark (odd order d=0) | 1 |
| Nonzero kernel mark in I_U | (I0-1)/(Y-1) |
| Kernel mark outside I_U | (K-I0)/(V-Y) |
| Even transport, c,d both in I_U, independent and H-orthogonal | (Y-I0)/[(Y-1)(2^(r-1)-2)] |
| Even transport, c outside I_U, nonzero d in I_U | (P-Y-K+I0)/[(V-Y)(Y-1)] |
| Even transport, c,d independent modulo I_U | (V-P)/[Y²(2^k-1)(2^(k-1)-2)] |

The even case d=0 uses the two kernel rows with mark c. All infeasible two-mark positions get zero, including c=d and the case c,d outside with equal quotient. In the last row the pair is symplectically orthogonal, as is automatic for the physical c,d.

The stabilizer of U is transitive on the relevant pairs of each row by the marked classification. This makes the fraction equal to the number of transport pairs for one representative S divided by the whole mark orbit. For both inside, each c outside the kernel determines its d, and H-orthogonality follows from alternation of the third power. For c outside and d inside, start with P preimages, subtract Y inside vectors and K-I0 outside kernel vectors. For both outside, the V-P remaining c each determine one outside d; their quotient pair is independent by square-zero. The denominators count ordered independent orthogonal pairs in a symplectic space, with Y² lifts in the last row.

For comparison, the alternate even parametrization in the alternating-target proof drops a two-dimensional piece and compensates with a preimage multiplicity. The larger symplectic space used here converts that multiplicity into the ordinary centralizer ratio; it is not another factor.

## Exhaustive replay through six labels

Tests each symmetric square-zero matrix against all labeled simple adjacency matrices. The centralizer implementation is adapted from Hadamard.

```js

const dot=(a,b)=>{let x=a&b,p=0;while(x){x&=x-1;p^=1;}return p;}, ap=(A,x)=>A.reduce((z,row,i)=>z|(dot(row,x)<<i),0), sq=A=>A.map(x=>ap(A,x));
function rank(A,n){A=A.slice();let r=0;for(let j=0;j<n;j++){let i=r;while(i<A.length&&!(A[i]>>j&1))i++;if(i===A.length)continue;[A[i],A[r]]=[A[r],A[i]];for(let k=r+1;k<A.length;k++)if(A[k]>>j&1)A[k]^=A[r];r++;}return r;}
const pow=k=>1n<<BigInt(k);
function sp(m){let z=pow((m/2)**2);for(let j=1;j<=m/2;j++)z*=pow(2*j)-1n;return z;}
function csp(a){
 let D=0,L=0,F=0,V=1n;
 for(let j=0;j<a.length;j++){
  const m=a[j],l=j+1;D+=m*l;L+=l*m*(m-1)/2;F+=m*(m+1)/2;V*=sp(m);
  for(let h=0;h<j;h++)L+=m*a[h]*(h+1);
 }
 return pow(D+L-F)*V;
}

function num(G){
 const n=G.length,c=(1<<n)-1,odd=n%2,d=G.reduce((a,b,i)=>a|((b>>i&1)<<i),0);
 if(!odd&&c===d)return 0n;
 const U=G.map((x,i)=>x^((d>>i&1)?d:0)),r=rank(U,n),k=n-odd-2*r;
 const ins=x=>rank([...U,x],n)===r;
 const t=csp([k,r]),Y=pow(r),V=pow(r+k),dI=ins(d),cI=ins(c);
 let H=0;
 if(!odd&&d&&cI&&dI){let z=0;while(ap(U,z)!==c)z++;H=dot(z,d);}
 let sum=0n;
 for(let a4=0;2*a4<=r;a4+=2){
  const a3=r-2*a4;if(a3>k||a3%2)continue;
  for(let a2=0;2*a2+a3<=k;a2+=2){
   const a1=k-2*a2-a3;if(a1%2)continue;
   const c0=csp([a1,a2,a3,a4]),K=pow(a1+a2+a3+a4),I=pow(a3+a4);
   let good=0n,all=1n;
   if(odd||!d){
    const mark=odd?d:c;
    if(!mark)good=1n;
    else if(ins(mark)){good=I-1n;all=Y-1n;}
    else{good=K-I;all=V-Y;}
   }else if(cI){
    if(!dI||H||r<4)continue;
    good=Y-I;all=(Y-1n)*(pow(r-1)-2n);
   }else if(dI){
    good=pow(r+k-a2)-Y-K+I;all=(V-Y)*(Y-1n);
   }else{
    if(ins(c^d)||k<4)continue;
    good=V-pow(r+k-a2);all=Y*Y*(pow(k)-1n)*(pow(k-1)-2n);
   }
   const q=t*good,den=c0*all;if(q%den)throw Error('noninteger '+[G,q,den]);
   sum+=q/den;
  }
 }
 return sum;
}
for(const n of [1,2,3,4,5,6]){
 const pairs=[],roots=new Map();for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 const mat=(m,b=false)=>{const A=Array(n).fill(0);pairs.forEach(([i,j],k)=>{if(m>>k&1){A[i]|=1<<j;A[j]|=1<<i;}});if(b)for(let i=0;i<n;i++)if(m>>(pairs.length+i)&1)A[i]|=1<<i;return A;};
 for(let m=0;m<1<<pairs.length;m++){const k=sq(mat(m)).join();roots.set(k,(roots.get(k)||0n)+1n);}
 let hist={};
 for(let m=0;m<1<<(pairs.length+n);m++){
  const G=mat(m,true);if(sq(G).some(x=>x))continue;
  const p=num(G),a=roots.get(G.join())||0n;
  if(p!==a)throw Error([n,G,String(p),String(a)]);
  hist[p]=(hist[p]||0)+1;
 }
 console.log({n,hist});
}

```
