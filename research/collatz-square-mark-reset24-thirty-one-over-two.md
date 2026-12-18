# The Collatz square-mark potential at reset 24 gives 31/2

Use [the marked residue potential](https://github.com/eliottcassidy2000/math/blob/2d941a12d8b6053c09564b89e70d3bedc27f3f2a/research/collatz-marked-square-exit-min-plus-budget-15.md) with [the mod-five register and exhaustive wildcard](https://github.com/eliottcassidy2000/math/blob/9eb7296260b47b990cbb74df9378a2763888059a/research/collatz-square-mark-mod5-tighter-potential-77-over-5.md). Raise the reset by one to 24, keeping one extra known exponent (16). The resulting exact inequalities prove **2(k+h)≥31m**, so fewer than **16.678%** of odd sites can be marked on [Banthia's stated inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md). This only restricts square-sum marked cycle shapes.

At the previous price the tight graph admits a reset-bearing closed walk with costs (13,15,13,23,13). Raising the reset alone would risk incorrectly throwing away a legitimate 23-edge: we instead enumerate every such cheap word and retain the source register through it. The higher exponent wildcard remains exhaustive because exponents 18,20,…,70 are all dyadically zero mod 4096 and visit every even class modulo 54 for mod 81.

For reset 24 the known exponents are 2,4,…,16. A source exponent at least 18 already costs ≥25 at spacing four. A 12-move segment plus its forced successor still costs ≥39 over two marks, by the [deferred bound](https://github.com/eliottcassidy2000/math/blob/e3718cf13bde89929935459f5b9ea8567b3472c3/research/collatz-square-exit-deferred-cost-thirteen-move-budget.md). It supplies slack 2·39−2·31=16, exactly the potential span, so no extra assumption on the paired seam is made. Expenses ≥24 give slack at least 17. The cheap moves check their own potential inequality and the result follows by telescoping on a cycle.

```js
    function pw(e,m){let x=1;while(e-->0)x=2*x%m;return x;}
    function comp(n,k){if(!k)return n===0?[[]]:[];const z=[];
      for(let x=1;x<=n-k+1;x++)for(const q of comp(n-x,k-1))z.push([x,...q]);
      return z;}
    function local(a,w,c,m,step){
      const A=pw(a,m),C=pw(c,m);let J=0,Q=1,P=1;
      for(const b of w){J=(3*J+Q)%m;Q=Q*pw(b,m)%m;P=3*P%m;}
      const K=((P+J*(A+3))*(C+3)+Q*(A+3))%m;
      const V=Q*(A+3)*C%m,W=3*P*(C+3)%m;
      const S=new Set();
      for(let u=0;u<m;u+=step)S.add(V*u*u%m);
      for(let t=0;t<m;t+=step)if(S.has((K+W*t*t)%m))return true;
      return false;
    }

function graph(K,pr){
let M=pr.reduce((x,y)=>x*y,1);
const S=pr.map(p=>new Set(Array.from({length:p},(_,x)=>x*x%p)));
const ex=Array.from({length:Math.floor((K-8)/2)},(_,i)=>2*i+2), N=M*ex.length+1, E=[];
let mod=(v,p)=>(v%p+p)%p;function inv(x,p){let a=x,b=p,c=1,d=0;while(b){let q=Math.floor(a/b);[a,b,c,d]=[b,a-q*b,d,c-q*d];}if(a!==1)throw Error();return mod(c,p);}
const mark=ex.map(a=>{let R=pr.map(p=>[pw(a,p)+3,inv(pw(a,p),p)]);return Uint8Array.from({length:M},(_,x)=>pr.every((p,i)=>S[i].has(mod((x*R[i][0]+1)*R[i][1],p))));});
const ids=(a,x)=>(a/2-1)*M+x;
for(let n=13;n<K;n++)for(let g=4;g<=(n-1)/2;g++)for(let a=2;a<=n-2*g+1;a+=2)for(const w of comp(n-g-a,g-1))if(w.at(-1)&1){
 if(!local(a,w,2,9,3)&&!local(a,w,4,9,3)&&!local(a,w,6,9,3))continue;
 const valid=c=>local(a,w,c,81,3)&&local(a,w,c,4096,2);
 const low=ex.filter(valid); const hi=Array.from({length:27},(_,i)=>Math.max(12,ex.at(-1)+2)+2*i).some(valid);
 if(!hi&&!low.length)continue;
 let J=0,Q=1,F=1;for(let b of [a,...w]){J=(3*J+Q)%M;Q=Q*pw(b,M)%M;F=3*F%M;}
 const z=inv(Q,M);
 for(let x=0;x<M;x++)if(mark[a/2-1][x]){let y=mod((F*x+J)*z,M);for(let c of low)if(mark[c/2-1][y])E.push([ids(a,x),ids(c,y),n]);if(hi)E.push([ids(a,x),N-1,n]);}
}
return {E,N,K};
}
function check(G,p,q){
let {E,N,K}=G,d=new Int32Array(N);
for(let i=0;i<=N;i++){
 let changed=false;
 for(const [j,k,n] of E){const x=d[j]+q*n-p;if(x<d[k]){d[k]=x;changed=true;}}
 let mn=0;for(let j=0;j<N;j++)if(d[j]<mn)mn=d[j];
 const f=mn+q*K-p;for(let j=0;j<N;j++)if(d[j]>f){d[j]=f;changed=true;}
 if(!changed)return Array.from(d);
}
return null;
}
const G=graph(24,[5,11,23]), d=check(G,31,2);
if(!d||G.N!==10121||G.E.length!==170415||Math.min(...d)!==-16||
   Math.max(...d)!==0)throw Error("unexpected certificate");
for(const [i,j,n] of G.E)if(d[j]-d[i]>2*n-31)throw Error("cheap edge");
if(Math.max(...d)-Math.min(...d)>Math.min(48-31,78-62))throw Error("reset or paired edge");
```
