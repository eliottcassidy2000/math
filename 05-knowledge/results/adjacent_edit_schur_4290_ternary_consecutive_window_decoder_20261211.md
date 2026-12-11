# Consecutive cyclotomic frames decode capped signed rows without enumerating them

Independently close the last stage of [Euler's radical-4290 certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1797030991465239) by a different local oracle. The 25 surviving scalar residue classes are charged **at least 5046** on the 4290 budget, compared with 4502 from the smaller capped scalar oracle. The initial exclusion of all other scalar classes is still Euler's. The extra strength comes from a bounded *integral frame*: the entire allowable signed row is uniquely determined by a single ternary polynomial remainder.

## Consecutive-window decoder

For a retained radical B, strip prime R and use the primitive B-root w. In residue j modulo R the sites up to total cost cap C occur at x=j+R l, where l runs through a consecutive interval [L_j,U_j]. Set u=w^R, and a=R^(-1) mod B. Then their common value has form

    u^(aj+L_j) Σ_(i=0)^(n_j−1) c_i u^i,   c_i in {−1,0,1},

where n_j=U_j−L_j+1. If n_j<=phi(B), multiplication by u^(-aj−L_j) puts the entire row in the monic power basis of Z[u]/Phi_B. Reduce that polynomial ring modulo 3. The consecutive prefix remains linearly independent, even if the cyclotomic polynomial becomes inseparable in characteristic three: monicity, not squarefreeness, gives the basis, and u^B=1 makes the rotating unit invertible. Each of the three coefficients has a distinct reduction. Thus for a given projected common value, the cost of a signed representative of cost <=C must be exactly the weighted sum of the nonzero prefix positions of the rotated remainder, with no nonzero coefficients outside the prefix. If either condition fails, charge C+1. This is a valid lower bound even if two actual field elements have the same mod-three remainder.

For B=330 and R=13, cap C=510 gives at most 79 sites per row versus phi(B)=80, so there is no per-row capped enumeration. An actual chart of total cost <=BR must have a row with cost <=B. Enumerate only those anchor subsets modulo overall sign. Filter them by Euler's already established 25 possible scalar values (using the independent field F_330000001), and apply the ternary decoder to the literal signed anchor. There are 16,883,438 anchor subsets including the empty roots, 13 scalar zeros all empty, and 101 qualifying anchor occurrences. The smallest relaxed sum is 5046, seen at the anchor +1 at site zero, with row charges

    0, 495, 511, 511, 165, 330, 511, 511, 330, 165, 511, 511, 495.

All 25 scalar values have empirical decoded costs at least 5046, reaching 5058 for the largest |j| among the surviving powers. This closes the terminal stage without enumerating any signed cap-510 rows. Together with the scalar screen and the existing strip reductions, it supports the completed five-prime classification; it says nothing about six-prime supports.

## Replay

```js
function contrast(ps,R,fold=false){
 let M=ps.reduce((a,b)=>a*b,1),N=M*R,best=-1,out=null;
 function rec(i,C,da){if(i===ps.length){ let local=1e30,tt=0;
   for(let a of C){let t=((a%M)+M)%M,total=0;for(let j=0;j<R;j++){
      let x=j*M,b=N;for(let c of C){let k=((x-c+t)%N+N)%N;k=Math.min(k,N-k);b=Math.min(b,k);}total+=b;
   }if(total<local){local=total;tt=t;}} if(local>best){best=local;out=[da,tt];}
   return;
 }
 let p=ps[i];for(let d=1;d<=Math.floor(p/2);d++)rec(i+1,C.concat(C.map(c=>c+d*N/p)),da.concat(d));
 }rec(0,[0],[]);return {best,N,out};
}
function cycl(M){
 const D={};for(let m=1;m<=M;m++)if(M%m===0){
  let f=Array(m+1).fill(0);f[0]=-1;f[m]=1;
  for(const [d,b] of Object.entries(D))if(m%d===0){
   const q=Array(f.length-b.length+1).fill(0);
   for(let i=f.length-1;i>=b.length-1;i--){
    const x=f[i],j=i-b.length+1;q[j]=x;
    if(x)for(let k=0;k<b.length;k++)f[j+k]-=x*b[k];
   }
   if(f.some(Boolean))throw Error("nonzero remainder");f=q;
  }D[m]=f;
 }return D[M];
}

function spanFiltered(B,R,C,H=B){
 const F=cycl(B),D=F.length-1,W=Math.ceil(D/32),mod=(x,m)=>(x%m+m)%m;
 const q=330000001,qb=330000001n,root=46418452n,z=[];
 let w=1n;for(let i=0;i<B;i++){z.push(Number(w));w=w*root%qb;}if(w!==1n)throw Error("period");
 const small=new Set();for(let j=-12;j<=12;j++){const a=z[mod(j,B)];small.add(a);small.add(q-a);}
 let a=1;while(a*R%B!==1)a++;
 const P=Array.from({length:B},()=>[new Uint32Array(W),new Uint32Array(W)]);let v=Array(D).fill(0);v[0]=1;
 for(let i=0;i<B;i++){for(let j=0;j<D;j++)if(v[j])P[i][v[j]-1][j>>5]|=1<<(j&31);const c=v.at(-1);v=[0,...v.slice(0,-1)].map((x,j)=>mod(x-c*F[j],3));}
 if(v[0]!==1||v.slice(1).some(Boolean))throw Error("period mod 3");
 const weights=[],last=[],st=[];
 for(let j=0;j<R;j++){
  const l=Math.ceil((-C-j)/R),u=Math.floor((C-j)/R),n=u-l+1;
  if(n>D)throw Error("nonunique");
  st.push(mod(a*j+l,B));weights.push(Array.from({length:n},(_,i)=>Math.abs(j+(l+i)*R)));
  last.push(Array.from({length:W},(_,i)=>i<(n>>5)?0:i>(n>>5)?-1:~((1<<(n&31))-1)));
 }
 const A=Array.from({length:R},()=>[new Uint32Array(W),new Uint32Array(W)]);
 function update(ex,s){
  for(let j=0;j<R;j++){
   const T=A[j],[lo,hi]=P[mod(ex-st[j],B)],u=s===1?lo:hi,v=s===1?hi:lo,x=T[0],y=T[1];
   for(let k=0;k<W;k++){
     const c=x[k],d=y[k],e=u[k],f=v[k],g=~(c|d),h=~(e|f);
     x[k]=(c&h)|(g&e)|(d&f);y[k]=(d&h)|(g&f)|(c&e);
   }
  }
 }
 function rowCost(j){
    const x=A[j][0],y=A[j][1];let s=0;
    for(let w=0;w<W;w++)if((x[w]|y[w])&last[j][w])return C+1;
    for(let w=0;w<W;w++){let u=x[w]|y[w];while(u){const b=u&-u;u^=b;s+=weights[j][(w<<5)+31-Math.clz32(b)];if(s>C)return C+1;}}
    return s;
 }
 let best=Infinity,visits=0,zero=0,seen=0,bw=null,all=new Map();
 for(let j=0;j<R;j++){
   const S=[];for(let x=-H;x<=H;x++)if(mod(x,R)===j)S.push([Math.abs(x),mod(a*x,B),x,z[mod(x,B)]]);
   S.sort((a,b)=>a[0]-b[0]);const path=[];
   function walk(k,w,h){
    visits++;if(h===0)zero++;
    if(path.length&&small.has(h)){
      seen++;
      for(const [x,e,s] of path)update(e,s);
      let r=0;const charges=[];for(let j=0;j<R;j++){const v=rowCost(j);r+=v;charges.push(v);}
      const f=Math.min(h,q-h);all.set(f,Math.min(r,all.get(f)??Infinity));
      if(r<best){best=r;bw={j,path:path.slice(),charges};}
      for(const [x,e,s] of path)update(e,-s);
    }
    for(let i=k;i<S.length;i++){
      const [c,e,x,u]=S[i];if(w+c>H)break;
      path.push([x,e,1]);walk(i+1,w+c,h+u>=q?h+u-q:h+u);path.pop();
      if(path.length){path.push([x,e,-1]);walk(i+1,w+c,h-u<0?h-u+q:h-u);path.pop();}
    }
   }
   walk(0,0,0);
 }
 return{B,R,C,H,best,bw,visits,zero,seen,all:[...all].sort((a,b)=>a[1]-b[1])};
}

const q=spanFiltered(330,13,510);
if(q.best!==5046||q.visits!==16883438||q.zero!==13||q.seen!==101||q.all.length!==25)throw Error(JSON.stringify(q));

```
