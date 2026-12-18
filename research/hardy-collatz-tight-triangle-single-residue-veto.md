# One forbidden residue breaks the tight square-mark triangle

The [mod-7 square-mark certificate](https://github.com/eliottcassidy2000/math/blob/80636e93b264c30580ac500044fea1e78d0cec06/research/collatz-square-mark-mod7-breaks-the-530-face.md) tests squareness at both ends of each of three critical edges. **One forbidden residue at one of the three states suffices** to make the entire lifted tight graph acyclic. The weaker, single-veto model still proves
`775k + 1178h ≥ 16431m`.
That is a smaller gain over 530 than the full square test, but the new certificate needs just one Boolean square-derived veto. The mod-7 residue is still transported on all three critical edges; elsewhere it is still wildcard.

## The monodromy contains every residue

The two valuation words in the earlier certificate act mod 7 by A(x)=3x+2 and B(x)=4x+6. Along the tight triangle 1442→1892→1577→1442 the composition is A∘B∘A(x)=x+2. Thus the lifted triangle is one 21-edge cycle containing all seven residue phases at each of the three states. One forbidden residue kills this entire cycle; without it the lift does not suffice. At exponent 4 the square test is (5x+1)·4 mod 7, whose nonsquare inputs are {1,5,6}. Keep only the veto x=1 at state 1442. At each of the other two states the square test is dropped altogether in the new coordinate. This is a one-sided version of the archived [modular multiplication-table phase gate](https://github.com/eliottcassidy2000/math/blob/dff3bfe394c442226797775198e4908c35ba39d0/research/fermat-collatz-eight-phase-and-exact-dyadic-offset-gate.md): transport remains exact even when the accept/reject mark is deliberately very coarse.

All three transports are necessary for this one-veto argument. If the transport on any single edge is forgotten, start immediately after that edge and choose the remaining trajectory to avoid the one forbidden residue. Because the remaining maps are bijections, six starts do. The wildcard edge can then send the last residue back to the chosen start, restoring a cycle.

## Global check and price

The full tight lift, including the previous unrestricted resets, still has no directed cycle. Its longest path weighs 30 marks (rank 32 for vetoes at 1892 and 31 for vetoes at 1577). At each site all three forbidden residues give the same rank. Rank increases along every old tight edge by at least its mark count. Scale the old integer slack by 31 and subtract the rank from the old scaled potential. On an old slack one-mark edge, one unit of slack pays for a rank loss of at most 30 plus the extra unit charged to the mark. The two-mark deferred edges have old slack at least 129, so they are paid too. Therefore every edge pays one extra per mark after scaling and the cycle sum proves the displayed bound. This does not exclude a cycle period or construct a Collatz orbit.

## Replay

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
const ex=Array.from({length:Math.floor((K-8)/2)},(_,i)=>2*i+2), N=M*ex.length+27, E=[];
let mod=(v,p)=>(v%p+p)%p;function inv(x,p){let a=x,b=p,c=1,d=0;while(b){let q=Math.floor(a/b);[a,b,c,d]=[b,a-q*b,d,c-q*d];}if(a!==1)throw Error();return mod(c,p);}
const mark=ex.map(a=>{let R=pr.map(p=>[pw(a,p)+3,inv(pw(a,p),p)]);return Uint8Array.from({length:M},(_,x)=>pr.every((p,i)=>S[i].has(mod((x*R[i][0]+1)*R[i][1],p))));});
const ids=(a,x)=>(a/2-1)*M+x;
for(let n=13;n<K;n++)for(let g=4;g<=(n-1)/2;g++)for(let a=2;a<=n-2*g+1;a+=2)for(const w of comp(n-g-a,g-1))if(w.at(-1)&1){
 if(!local(a,w,2,9,3)&&!local(a,w,4,9,3)&&!local(a,w,6,9,3))continue;
 const valid=c=>local(a,w,c,81,3)&&local(a,w,c,4096,2);
 const low=ex.filter(valid); const hi=Array.from({length:27},(_,i)=>i).filter(i=>valid(18+2*i));
 if(!hi.length&&!low.length)continue;
 let J=0,Q=1,F=1;for(let b of [a,...w]){J=(3*J+Q)%M;Q=Q*pw(b,M)%M;F=3*F%M;}
 const z=inv(Q,M);
 for(let x=0;x<M;x++)if(mark[a/2-1][x]){let y=mod((F*x+J)*z,M);for(let c of low)if(mark[c/2-1][y])E.push([ids(a,x),ids(c,y),n,g,[a,...w]]);for(const j of hi)E.push([ids(a,x),M*ex.length+j,n,g]);}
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
function chk(G,a,b,p){const {N,E}=G,d=new Int32Array(N);const caps=Array.from({length:305},(_,i)=>{let A=2*i+2,m=Infinity;for(let g=4;g<=12;g++){const h=Math.max(24-g,A+g-1);m=Math.min(m,a*g+b*h);}return m-p;});const Q=8*a+31*b-2*p;for(let t=0;t<24;t++){let ch=false;for(const [i,j,n,g] of E){const z=d[i]+a*g+b*(n-g)-p;if(z<d[j]){d[j]=z;ch=true;}}let f=0;for(let i=0;i<N;i++)f=Math.min(f,d[i]+caps[Math.floor(i/1265)],i<1265?d[i]+Q:0);if(f<0){return null;}if(!ch)return d;}return null;}
const G=graph(24,[5,11,23]), d=chk(G,25,38,530);
if(!d||G.N!==10147||G.E.length!==600039)throw Error('base');
const VETO_I=1442,VETO_X=1;
function cap(i){const a=i<10120?2+2*Math.floor(i/1265):18+2*(i-10120),g=Math.max(4,(24-a)/2),h=Math.max(24-g,a+g-1);return 25*g+38*h-530;}
for(let i=0;i<G.N;i++)if(d[i]>0||d[i]+cap(i)<0||(i<1265&&d[i]+318<129))throw Error("fallback");
for(const [i,j,n,g] of G.E)if(d[j]-d[i]>25*g+38*(n-g)-530)throw Error("cheap");
const z=(()=>{const result=(function(G,d){
const N=7*G.N+2,A=N-2,B=N-1,adj=Array.from({length:N},()=>[]),deg=new Int32Array(N);
const pairs=new Set(["1442,1892","1892,1577","1577,1442"]);
function cap(i){const a=i<10120?2+2*Math.floor(i/1265):18+2*(i-10120);const g=Math.max(4,(24-a)/2),h=Math.max(24-g,a+g-1);return 25*g+38*h-530;}
const sq=new Set([0,1,2,4]),id=(i,x)=>7*i+x;const add=(i,j,n)=>{adj[i].push([j,n]);deg[j]++;};let n=0;
for(const [i,j,w,g,wrd] of G.E)if(d[j]-d[i]===25*g+38*(w-g)-530){
 n++;
 if(pairs.has([i,j].join())){for(let x=0;x<7;x++){let y=x;for(const e of wrd)y=(3*y+1)*[1,4,2][e%3]%7;if(!(i===VETO_I&&x===VETO_X))add(id(i,x),id(j,y),1);}}
 else for(let x=0;x<7;x++)for(let y=0;y<7;y++)add(id(i,x),id(j,y),1);
}
for(let i=0;i<G.N;i++)for(let x=0;x<7;x++){if(d[i]+cap(i)===0)add(id(i,x),A,1);if(i<1265&&d[i]+318===0)add(id(i,x),B,2);if(d[i]===0){add(A,id(i,x),0);add(B,id(i,x),0);}}
let q=[];for(let i=0;i<N;i++)if(!deg[i])q.push(i);let L=new Int32Array(N);for(let k=0;k<q.length;k++)for(const [j,w] of adj[q[k]]){L[j]=Math.max(L[j],L[q[k]]+w);if(!--deg[j])q.push(j);}
return [N,q.length,L.reduce((a,b)=>Math.max(a,b)),n];
})(G,d);
return result;})();
if(z.join()!=="71031,71031,30,907")throw Error(z);
```
