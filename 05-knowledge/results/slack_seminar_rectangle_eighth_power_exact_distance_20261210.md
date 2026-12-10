# The eighth coupled rectangle power has exact distance 73

For \(G=1+X+Y-XY\), the free tied convolution distance of \(G^8\) over characteristic zero is **73**. There is no assumption on aperture. This uses the [opposite valuation staircases](slack_seminar_rectangle_cubic_quartic_exact_frobenius_cutoffs_20261210.md) and the [fifth-power finite certificate](slack_seminar_rectangle_fifth_power_exact_distance_20261210.md), with a general bound on the allowed gaps.

If a multiple of \(G^k\) uses at most \(U\le(k+1)^2\) output terms, normalize one axis's occupied levels as \(0=n_0<\cdots<n_{L-1}=N\). The staircases give
\[
w_i\ \ge\ 1+\max(0,n_k-n_i,n_i-n_{L-1-k})
\quad\text{and}\quad
B_k(L)=\sum_i \max(1,k+1-i,k+2-L+i)
\]
as row lower bounds. Necessarily \(k+1\le L\le 2k\): for \(L\ge2k+1\), the positive contributions on the two ends are disjoint and \(B_k(L)=L+k(k+1)>(k+1)^2\). Moreover \(n_k-n_{L-1-k}\ge2k-L+1\); comparing the two extreme rows to their minimal consecutive-level bounds gives
\[
U\ \ge\ B_k(L)+N-L+1.
\]
So at most \(U-B_k(L)\) missing integer levels can be inserted. Enumerate those gaps and keep the level lists satisfying the stronger row bound.

For \(k=8,U=72\), there are just 11 possible level lists on either axis, giving 66 unordered pairs. For a given pair, the multiplier has bidegrees at most \((N_X-8,N_Y-8)\), because multiplying by \(G^8\) increases each width by eight. Over \(\mathbb F_{101}\), impose the off-grid zeros as linear equations in the multiplier coefficients. The resulting dimensions \(0,1,2,3,4\) occur \(37,19,7,2,1\) times respectively. In any nonzero output code of dimension \(t\), a word with the maximum possible zero set can be found by selecting \(t-1\) independent output linear forms and taking their common one-dimensional kernel. Indeed if the forms vanishing on a nonzero word spanned less than a hyperplane, an additional independent nonzero form could be imposed while keeping a nonzero word. The output code has dimension \(t\) by injectivity of multiplication by \(G^8\).

All 29 nonzero grid codes have minimum at least 73 (their minima are \(73,82,84,100\), occurring \(21,3,2,3\) times). A rational counterexample scales to a primitive integral multiplier; its reduction is nonzero modulo 101, still satisfies the off-grid zeros, and cannot gain any taps. This would contradict the certificate. \(G^8\) itself supplies 73.

This is an unrestricted characteristic-zero result and a finite prime certificate, not a claim that every positive characteristic has the same finite-window tiers.

## Exact replay (JavaScript, no dependencies)

~~~js
const out=(() => {

function coeff(k){let M=[[1]];for(let i=0;i<k;i++){const H=Array.from({length:i+2},()=>Array(i+2).fill(0));
for(let a=0;a<=i;a++)for(let b=0;b<=i;b++){H[a][b]+=M[a][b];H[a+1][b]+=M[a][b];H[a][b+1]+=M[a][b];H[a+1][b+1]-=M[a][b];}M=H;}return M;}
function B(k,L){let v=0;for(let i=0;i<L;i++)v+=Math.max(1,k+1-i,k+2-L+i);return v;}
function levels(k,U){
 let o=[];
 for(let L=k+1;L<=2*k;L++){
  let spare=U-B(k,L);if(spare<0)continue;
  let count=0,maxW=0, feasible=[];
  function go(N,left){
   if(N.length===L){
    let row=N.map(x=>1+Math.max(0,N[k]-x,x-N[L-k-1])),sum=row.reduce((a,b)=>a+b,0);
    if(sum<=U){count++;maxW=Math.max(maxW,N[L-1]);feasible.push({N,row,sum});}return;
   }
   for(let i=0;i<=left;i++)go([...N,N.at(-1)+1+i],left-i);
  }
  go([0],spare);o.push({L,spare,count,maxW,feasible});
 }
 return o;
}

const p=101, mod=x=>(x%p+p)%p;
const inv=Array(p).fill(0);for(let i=1;i<p;i++)for(let j=1;j<p;j++)if(i*j%p===1)inv[i]=j;
function kernel(A,n){
 let k=0, piv=[];
 for(let j=0;j<n;j++){
  let i=k;while(i<A.length&&!A[i][j])i++;
  if(i===A.length)continue;
  [A[i],A[k]]=[A[k],A[i]];
  const row=A[k],r=inv[row[j]];
  for(let x=j;x<n;x++)row[x]=row[x]*r%p;
  for(let t=0;t<A.length;t++)if(t!==k){const x=A[t][j];if(x)for(let l=j;l<n;l++)A[t][l]=mod(A[t][l]-x*row[l]);}
  piv.push(j);k++;if(k===A.length)break;
 }
 const O=[];
 for(let j=0;j<n;j++)if(!piv.includes(j)){const S=Array(n).fill(0);S[j]=1;for(let i=0;i<piv.length;i++)S[piv[i]]=mod(-A[i][j]);O.push(S);}
 return O;
}
function code(k,X,Y){
 const P=coeff(k),V=[];
 for(let i=0;i<=X.at(-1)-k;i++)for(let j=0;j<=Y.at(-1)-k;j++)V.push([i,j]);
 const off=[],A=[],positions=[];
 for(let i=0;i<=X.at(-1);i++)for(let j=0;j<=Y.at(-1);j++){
  const row=V.map(([a,b])=>mod(P[i-a]?.[j-b]??0));
  if(X.includes(i)&&Y.includes(j)){A.push(row);positions.push([i,j]);}else if(row.some(Boolean))off.push(row);
 }
 const B=kernel(off,V.length),g=A.map(row=>B.map(q=>mod(row.reduce((s,x,i)=>s+x*q[i],0))));
 return {t:B.length,g,B,V,positions};
}

function minweight(R,t){
 if(!t)return 0;
 let least=Infinity, hyper=0;
 const S=[];
 function go(i){
  if(S.length===t-1){
   const V=kernel(S.map(x=>x.slice()),t);
   if(V.length!==1)return;
   hyper++;
   const b=V[0],w=R.reduce((s,row)=>s+(row.reduce((u,x,j)=>u+x*b[j],0)%p!==0),0);
   least=Math.min(least,w);
   return;
  }
  for(let j=i;j<=R.length-(t-1-S.length);j++){S.push(R[j]);go(j+1);S.pop();}
 }
 go(0);return {least,hyper};
}
function go(k,U){
 const L=levels(k,U-1).flatMap(x=>x.feasible).map(q=>q.N);
 const h={},weights={},bad=[];let hyper=0,minimum=Infinity;
 for(let i=0;i<L.length;i++)for(let j=i;j<L.length;j++){
  const c=code(k,L[i],L[j]);h[c.t]=(h[c.t]??0)+1;
  if(!c.t)continue;
  const r=minweight(c.g,c.t);
  hyper+=r.hyper;minimum=Math.min(minimum,r.least);weights[r.least]=(weights[r.least]??0)+1;
  if(r.least<U)bad.push({N:L[i],M:L[j],r});
 }
 return {k,U,L:L.length,h,weights,hyper,minimum,bad};
}
return go(8,73);

})();
if(out.L!==11||out.minimum!==73||out.bad.length||out.hyper!==168887)
 throw Error(JSON.stringify(out));
console.log(out);
~~~
