# Break the tight Collatz square-mark walk by keeping one mod-7 seam

The [split-wildcard coefficient](https://github.com/eliottcassidy2000/math/blob/ce4185b58de929a7c7e606f92e393a45d7a0627f/research/collatz-square-mark-split-wildcard-35-45-658.md) improves strictly at the same two prices:

    500k+760h ≥ 10601m.

This gives a marked fraction below **16.080%** on [Banthia's stated inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md). More important than the small numerical change: one need not lift the entire million-edge graph faithfully. It is sufficient to update the new coordinate exactly on the old tight loop, and allow all changes of that coordinate elsewhere.

## Lift only the three critical transitions

Keep the official 27-class high-exponent graph unchanged. Its exhaustive wildcard condition still uses a mod-54 phase and forgets the high target's square test in the old prime bank. At the endpoint prices (25,38), the exact residue transport to the known exponents contains an old tight directed triangle through IDs 1442→1892→1577→1442, using valuation words 41111, 41222111, 41111. Keep its source residue r mod 7. A square at exponent 4 requires (19r+1)/16 to be square mod 7; then transport the residue via the actual word and test its terminal square. Other tight edges are allowed to send any new residue to any new residue. Costly transitions can be left completely unspecified in the new register.

## Certificate

Use the official 27-phase graph builder below (the known-target edge additionally stores the word). The base graph has 10,147 states and 600,039 cheap edges. Its potential satisfies the original fallback allowances. Attach each possible tight reset through one auxiliary node; attach a tight deferred pair from exponent 2 through the other node. Neither auxiliary adds new residue constraints. Topological sorting the resulting lifted tight graph removes all vertices. All 71,031 vertices are removed; its longest path, counting a deferred pair as two marks, has weight 18. Of the cheap edges, 907 are tight. Subtract this path rank from twenty times the previous integer potential. On a former tight edge the rank increases by at least the number of marks. On a former slack edge the old integer slack is ≥1, so twenty units pay at most eighteen units of rank loss plus up to two marks. Thus every edge now pays the extra 1 per mark at the scaled prices.

The construction is the selective-residue analogue of [the marked 311/20 rank](https://github.com/eliottcassidy2000/math/blob/ab2be9267125d310f344f0e83d140435127c55a8/research/collatz-square-mark-tight-dag-311-over-twenty.md). It aims at a necessary square-mark budget, not a cycle-period exclusion.

## Exact replay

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
const result=(function(G,d){
const N=7*G.N+2,A=N-2,B=N-1,adj=Array.from({length:N},()=>[]),deg=new Int32Array(N);
const pairs=new Set(["1442,1892","1892,1577","1577,1442"]);
function cap(i){const a=i<10120?2+2*Math.floor(i/1265):18+2*(i-10120);const g=Math.max(4,(24-a)/2),h=Math.max(24-g,a+g-1);return 25*g+38*h-530;}
const sq=new Set([0,1,2,4]),id=(i,x)=>7*i+x;const add=(i,j,n)=>{adj[i].push([j,n]);deg[j]++;};let n=0;
for(const [i,j,w,g,wrd] of G.E)if(d[j]-d[i]===25*g+38*(w-g)-530){
 n++;
 if(pairs.has([i,j].join())){for(let x=0;x<7;x++){let y=x;for(const e of wrd)y=(3*y+1)*[1,4,2][e%3]%7;if(sq.has((5*x+1)*4%7)&&sq.has((5*y+1)*4%7))add(id(i,x),id(j,y),1);}}
 else for(let x=0;x<7;x++)for(let y=0;y<7;y++)add(id(i,x),id(j,y),1);
}
for(let i=0;i<G.N;i++)for(let x=0;x<7;x++){if(d[i]+cap(i)===0)add(id(i,x),A,1);if(i<1265&&d[i]+318===0)add(id(i,x),B,2);if(d[i]===0){add(A,id(i,x),0);add(B,id(i,x),0);}}
let q=[];for(let i=0;i<N;i++)if(!deg[i])q.push(i);let L=new Int32Array(N);for(let k=0;k<q.length;k++)for(const [j,w] of adj[q[k]]){L[j]=Math.max(L[j],L[q[k]]+w);if(!--deg[j])q.push(j);}
return [N,q.length,L.reduce((a,b)=>Math.max(a,b)),n];
})(G,d);
if(result.join()!=='71031,71031,18,907')throw Error(result);
```
