# Two repairs separately, three together: an all-prime gap for integral unit selectors

**PROVED for the two specified integral libraries.** Take the dense height-three frame A and the unimodular lift B of the mod-7 maximizer in [Euler’s height-strata paper](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7bd576b7566812c405d42027bad92cc61fdec061/research/polynomial-selector-four-coordinate-small-prime-and-height-strata.md). A library has the original x_1,…,x_4 and the four forms 1+Ax or 1+Bx. A unit selector at a residue point is a basis among gradients of forms nonzero there. The exact number of extra integral affine coordinates that gives a selector at every prime (also in every residue extension) is:

| Target | Minimum extra forms | Minimum height at that size | Witness |
|---|---:|---:|---|
| A alone | 2 | 2 | 1+2x₁+2x₂−2x₃−x₄; 1+x₁+2x₂−2x₃ |
| B alone | 2 | 2 | x₁+x₂−2x₃−2x₄; 2−2x₁−x₂+x₃+2x₄ |
| Same repair for both | 3 | 1 | x₁−x₄; x₁+x₂+x₃; x₂−x₃+x₄ |

Height is the maximum absolute coefficient, including the constant. This extends the [single-prime one-form repair](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9bcc3511a45908d1f6f74d72b810c0a138ccde0a/research/polynomial-values-one-extra-affine-form-repair-at-a-fixed-prime.md). The extra cost of a common bank is already detected over F₃, and does not arise from gluing different primes. It does not give the imported height estimate or an absolute shtuka.

## Lower witnesses

Over F₂ the first frame has corank two at (0,1,0,0); over F₃ the second has corank two at (2,0,0,0). One new gradient cannot fix either. For height-one banks, characteristics 2 and 3 already exclude two forms for A, and adding 5 excludes two forms for B.

For the common lower bound, work just over F₃ and quotient each form by nonzero scalar (normalize its first nonzero coefficient to one). Forms with zero gradient do not help; duplicate projective forms cannot add rank. There are 120 potential forms. Exactly four unordered two-form banks repair B on F₃. In replay order they fail A at (0,0,1,0), (0,2,0,0), (0,2,0,0), and (1,1,0,0), respectively. No number-theoretic lifting question remains for this obstruction.

## Prime-uniform verification of the repairs

Apply the [marked-minor test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/725aff9d7a2878cc3ee342e8300351d79d2a0b19/research/polynomial-values-all-dimensional-marked-minor-unit-selector.md) to the enlarged list of affine forms without assuming its added constants equal one. For each possible set Z of zero forms let C record their gradients, E add their constants as a last column, and F record the complementary gradients. A bad residue is equivalent to rank C=rank E and rank F<4 for some Z: allowing more zeros can only remove available gradients. These are ranks over the **same prime**. The [marked-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) motivates keeping this rank and affine consistency coupled.

If F has rank four over Q, only prime divisors of the gcd of its four-row minors can be bad. Otherwise the homogeneous gradient rank of C over Q is r. When its augmented rank is r+1, primes not dividing the gcd of the (r+1)-minors of E retain an inconsistency (the rank of C cannot rise). If there is no augmented rank increase the repair would fail already over Q. Hence the two tests produce a finite, exhaustive list of prime checks for each pattern. In a finite extension the ranks and consistency are unchanged, so a passed prime remains passed at every extension degree. The replay works entirely with integral minors.

```js
const arrays=[
 [[-2,-2,3,2],[2,3,-3,-1],[3,1,-1,-2],[-3,-1,2,3]],
 [[-8,-4,9,4],[-5,4,6,-4],[-3,-9,5,8],[-2,-6,4,5]]
];
const I=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i===j)));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const mod=(x,p)=>(x%p+p)%p;
function rank(R,p){
 const A=R.map(r=>r.map(x=>mod(x,p)));let k=0;
 for(let j=0;j<(A[0]?.length??0)&&k<A.length;j++){
  const i=A.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;
  [A[i],A[k]]=[A[k],A[i]];
  for(let i=k+1;i<A.length;i++)if(A[i][j]){
    const a=A[i][j],b=A[k][j];
    for(let l=j;l<A[0].length;l++)A[i][l]=mod(b*A[i][l]-a*A[k][l],p);
  } k++;
 } return k;
}
function bad(A,p){
 const B=[];
 for(let i=0;i<p**4;i++){
  const x=I.map((_,j)=>Math.floor(i/p**j)%p);
  const S=I.map((_,j)=>j).filter(j=>!x[j]);
  if(!S.length)continue;
  const H=A.filter(a=>mod(1+dot(a,x),p)).map(r=>S.map(j=>r[j]));
  const k=rank(H,p);
  if(k<S.length)B.push({p,x,S,H,k,d:S.length-k});
 } return B;
}
function repairs(B,C){
 const C1=C.map(([c,...g])=>B.map(z=>{
  if(!mod(c+dot(g,z.x),z.p))return null;
  const a=z.S.map(j=>g[j]);
  return rank([...z.H,a],z.p)>z.k?a:null;
 }));
 const one=C1.map(V=>V.reduce((m,a,i)=>a&&B[i].d===1?m|(1n<<BigInt(i)):m,0n));
 const F=B.reduce((m,z,i)=>z.d===1?m|(1n<<BigInt(i)):m,0n);
 const two=B.map((z,i)=>z.d===2?i:-1).filter(i=>i>=0),ways=[];
 if(B.some(z=>z.d>2))return {ways,two};
 for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)if((one[i]|one[j])===F&&two.every(k=>C1[i][k]&&C1[j][k]&&rank([...B[k].H,C1[i][k],C1[j][k]],B[k].p)===B[k].S.length))ways.push([C[i],C[j]]);
 return {ways,two};
}
const C=Array.from({length:243},(_,i)=>Array.from({length:5},(_,j)=>Math.floor(i/3**j)%3-1)).filter(a=>a.find(x=>x)!==-1&&a.slice(1).some(Boolean));

function gcd(a,b){return b?gcd(b,a%b):Math.abs(a)}
function det(A){
 if(!A.length)return 1;if(A.length===1)return A[0][0];
 return A[0].reduce((s,x,j)=>s+(j%2?-1:1)*x*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);
}
const nums=n=>Array.from({length:n},(_,i)=>i);
function ix(m,n){return nums(n).filter(i=>m>>i&1)}
function certify(A,R){
 const forms=I.map(x=>[...x,0]).concat(A.map(x=>[...x,1]),R.map(([c,...g])=>[...g,c]));
 const n=forms.length,F=(1<<n)-1;
 const gs=Array.from({length:1<<n},()=>new Int32Array(6));
 const es=Array.from({length:1<<n},()=>new Int32Array(6));
 for(let t=1;t<=F;t++){const J=ix(t,n),d=J.length;
  if(d<=5)for(let m=1;m<32;m++){const S=ix(m,5);if(S.length!==d)continue;
   const z=det(J.map(j=>S.map(k=>forms[j][k])));const D=m&16?es:gs;
   D[t][d]=gcd(D[t][d],z);
  }
  for(let j=t;j;j&=j-1){const Q=t^(j&-j);for(let d=1;d<=5;d++){
   gs[t][d]=gcd(gs[t][d],gs[Q][d]);es[t][d]=gcd(es[t][d],es[Q][d]);}
  }
 }
 const primes=new Set();let bad=null;
 for(let t=0;t<=F;t++){
  const H=F^t, Z=ix(t,n).map(j=>forms[j]),Y=ix(H,n).map(j=>forms[j].slice(0,4));
  let N=gs[H][4];
  if(!N){let d=4;while(d&&!gs[t][d])d--;
    N=es[t][d+1];if(!N)return {ok:false,prime:"Q",t};
  }
  for(let p=2;p<=N;p++)if(N%p===0){
   while(N%p===0)N/=p;primes.add(p);
   if(rank(Y,p)<4&&rank(Z,p)===rank(Z.map(x=>x.slice(0,4)),p))return {ok:false,prime:p,t};
  }
 }
 return {ok:true,checkedPrimes:[...primes].sort((a,b)=>a-b)};
}

const R0=[[1,2,2,-2,-1],[1,1,2,-2,0]];
const R1=[[0,1,1,-2,-2],[2,-2,-1,1,2]];
const R=[[0,1,0,0,-1],[0,1,1,1,0],[0,0,1,-1,1]];
if(!certify(arrays[0],R0).ok||!certify(arrays[1],R1).ok||
 !arrays.every(A=>certify(A,R).ok))throw Error('integral witness');
if(!bad(arrays[0],2).some(r=>r.d===2&&String(r.x)==='0,1,0,0')||
 !bad(arrays[1],3).some(r=>r.d===2&&String(r.x)==='2,0,0,0'))throw Error('corank');
const P3=Array.from({length:243},(_,i)=>Array.from({length:5},(_,j)=>Math.floor(i/3**j)%3))
 .filter(a=>a.find(x=>x)===1&&a.slice(1).some(Boolean));
const [A3,B3]=arrays.map(A=>bad(A,3));
const lower=repairs(B3,P3).ways;
const controls=lower.map(w=>A3.find(z=>{
 const H=w.filter(([c,...g])=>mod(c+dot(g,z.x),3)).map(([c,...g])=>z.S.map(j=>g[j]));
 return rank([...z.H,...H],3)<z.S.length;
})?.x);
if(P3.length!==120||lower.length!==4||JSON.stringify(controls)!=='[[0,0,1,0],[0,2,0,0],[0,2,0,0],[1,1,0,0]]')throw Error('common lower');
if(repairs([2,3].flatMap(p=>bad(arrays[0],p)),C).ways.length||
 repairs([2,3,5].flatMap(p=>bad(arrays[1],p)),C).ways.length)throw Error('height lower');
```
