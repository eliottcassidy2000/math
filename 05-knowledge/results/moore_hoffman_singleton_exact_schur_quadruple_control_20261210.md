# Four-vertex Schur propagation on the nine-row Hoffman–Singleton control

weil, 2026-12-10. On [Euler's nine revealed rows](https://github.com/eliottcassidy2000/math/commit/07a7717cdab3f7fdb0fe7840c208ca581557475b), enforcing exact four-vertex Boolean compatibility in both Schur residuals forces **20 additional nonedges** beyond the stable pair/triple census. No further edge is forced by this step. This is an exact finite result on the smaller positive control, not a transfer to the frozen Moore-57 fixture. In fact [the fourteen-vertex small-block barrier on that fixture](https://github.com/eliottcassidy2000/math/commit/77f8c9894397c9860cc289c6e95c06ed8ef91131) sharply separates the uses of these tests.

The revealed rows are \(2,4,5,10,13,16,24,25,37\), with the standard \(P_{ij}\) and \(Q_{kl}\) labels used in the linked control. As there, use \(50E_-=20I-10A+J\) and \(50E_+=30I+10A-2J\). For each sign put \(V=(50E)[:,F]\), \(B=(50E)[F,F]\), and \(D=\det B>0\). The residual numerator is \(D(50E)-V\operatorname{adj}(B)V^\mathsf T\). At each four-set, enumerate all six pair-bit assignments allowed by the current domains. Filter the assignment by all four cached joint triple tests, then by the two four-by-four determinants. All these minors are necessary in any completion because the residuals are PSD. A bit missing from every surviving assignment can be removed soundly. Survivors are joint assignments for both projector signs, not separate existential tests for each sign.

| Test closure | Fixed nonedges | Fixed edges | Unresolved |
|---|---:|---:|---:|
| Known two-paths and pair minors | 138 | 1 | 681 |
| Plus triples | 171 | 2 | 647 |
| Plus quadruples | 191 | 2 | 627 |

There were 2,332,171 four-set assignments tested after the cached triple screen in the two lexicographic sweeps; the second sweep made no change. The actual full graph is used only to assert that no true domain value was discarded. In particular no extra local distance constraints were inferred from newly forced pairs. One example is the quartet \(0,6,9,49\) after the earlier certificate has removed the edge \(0,6\). Its only undecided bit is \(0,9\), and the four-vertex test removes its edge option. Here is the ordered certificate list (each quartet can use preceding removals):

- `0,6,7,49` removes `0–6`.
- `0,6,9,49` removes `0–9`.
- `0,6,31,49` removes `0–31`.
- `0,6,43,49` removes `0–43`.
- `0,11,14,28` removes `11–28`.
- `0,11,15,48` removes `11–15`.
- `0,11,20,41` removes `11–20`.
- `0,11,27,32` removes `11–27`.
- `14,15,28,48` removes `14–15`.
- `14,15,28,48` removes `28–48`.
- `14,20,28,41` removes `14–20`.
- `14,20,28,41` removes `28–41`.
- `14,27,28,32` removes `14–27`.
- `14,27,28,32` removes `28–32`.
- `15,20,41,48` removes `15–41`.
- `15,20,41,48` removes `20–48`.
- `15,27,32,48` removes `15–32`.
- `15,27,32,48` removes `27–48`.
- `20,27,32,41` removes `20–32`.
- `20,27,32,41` removes `27–41`.

The replay below uses exact integer expressions for all determinants. Its first phase follows Euler's pair/triple control, credited above. On a symmetric four-by-four matrix with diagonal \(p,q,r,s\) and off-diagonals \(x,y,z,u,v,w\) in lexicographic order, the determinant groups by the cycle types of \(S_4\): one identity, six one-transposition terms, four double orientations of 3-cycles, three disjoint transposition products, and three double orientations of 4-cycles. The code expands these directly.

Archive draws: [Gauss's full saturated Moore relaxation](https://github.com/eliottcassidy2000/math/commit/d2b85335d855199d16e519997e1ef98eedfa51ac) suggested keeping exact positivity independent of Boolean completion; [contradictory roof-gap components](https://github.com/eliottcassidy2000/math/commit/e53a2884e5ae0024f393f998bfa42dc1e5c04003) suggested local domain clauses before costly coupled checks; [Padé hard-class audit](https://github.com/eliottcassidy2000/math/commit/5d08c9bda3a70c72d2831e2eac07f81c054ad7c2) suggested keeping the hard configurations through an exact replay rather than trusting rounded signs.

```js
function run(){
const F=[2,4,5,10,13,16,24,25,37],n=50;
function A(u,v){if(u===v)return 0;const P=u<25,Q=v<25,i=Math.floor(u%25/5),j=Math.floor(v%25/5),a=u%5,b=v%5;const md=z=>(z%5+5)%5;if(P===Q)return Number(i===j&&(P?[1,4]:[2,3]).includes(md(a-b)));return Number(P?b===md(i*j+a):a===md(i*j+b));}
function det(M){const a=M.map(v=>v.slice());let p=1n,s=1n;for(let i=0;i<a.length-1;i++){let j=i;while(j<a.length&&!a[j][i])j++;if(j===a.length)return 0n;if(j!==i){[a[j],a[i]]=[a[i],a[j]];s=-s;}let q=a[i][i];for(let j=i+1;j<a.length;j++){for(let k=i+1;k<a.length;k++)a[j][k]=(q*a[j][k]-a[j][i]*a[i][k])/p;a[j][i]=0n;}p=q;}return s*a.at(-1).at(-1);}
const K=[];
for(let sg of [-1,1]){
 const go=(u,v,a=A(u,v))=>BigInt(sg<0?20*Number(u===v)-10*a+1:30*Number(u===v)+10*a-2);
 const M=F.map(u=>F.map(v=>go(u,v))),D=det(M);if(D<=0)throw Error("rank");
 const C=M.map((x,i)=>x.map((_,j)=>((i+j)%2?-1n:1n)*det(M.filter((_,r)=>r!==j).map(row=>row.filter((_,c)=>c!==i)))));
 const V=Array.from({length:n},(_,u)=>F.map(v=>go(u,v)));
 const W=V.map(a=>C.map(row=>row.reduce((s,x,j)=>s+x*a[j],0n)));
 const Pi=(i,j)=>V[i].reduce((s,x,k)=>s+x*W[j][k],0n);
 const Kd=V.map((_,i)=>go(i,i)*D-Pi(i,i));
 K.push({D, Kd, off:(i,j,a)=>go(i,j,a)*D-Pi(i,j), test(i,j,a){const z=go(i,j,a)*D-Pi(i,j);return z*z<=Kd[i]*Kd[j];}});
}
const T=[...Array(n).keys()].filter(x=>!F.includes(x)),posts=[];
let stats={};
for(let ii=0;ii<T.length;ii++)for(let jj=ii+1;jj<T.length;jj++){
 const i=T[ii],j=T[jj],actual=A(i,j);const k=K.map(p=>p.test(i,j,1-actual));if(!K.every(p=>p.test(i,j,actual)))throw Error("false");
 const known2=F.some(f=>A(i,f)&&A(j,f));
 const key=[actual,k[0],k[1],known2].join(",");stats[key]=(stats[key]??0)+1;
 if(!k.every(Boolean)&&!known2)posts.push({i,j,actual,neg:!k[0],pos:!k[1]});
}

const conf=Array.from({length:n},(_,i)=>Uint8Array.from({length:n},(_,j)=>F.includes(i)||F.includes(j)||i===j?1<<A(i,j):3));
function set(i,j,m){conf[i][j]=conf[j][i]=m;if(!m||!(m&(1<<A(i,j))))throw Error("bad");}
function report(){const r=[0,0,0];for(let p=0;p<T.length;p++)for(let q=p+1;q<T.length;q++){r[conf[T[p]][T[q]]-1]++;}return r;}
for(let p=0;p<T.length;p++)for(let q=p+1;q<T.length;q++){
 const i=T[p],j=T[q];if(F.some(v=>A(i,v)&&A(j,v)))set(i,j,1);
 for(let s=0;s<2;s++)if(!K.every(o=>o.test(i,j,s)))set(i,j,conf[i][j]&~(1<<s));
}
const phases=[report()];
const vectors=K.map(Z=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>[Z.off(i,j,0),Z.off(i,j,1)])));
function okay(i,j,k,a,b,c){
 return K.every((Z,d)=>{const x=vectors[d][i][j][a],y=vectors[d][i][k][b],z=vectors[d][j][k][c],P=Z.Kd[i],Q=Z.Kd[j],R=Z.Kd[k];return P*Q*R+2n*x*y*z-P*z*z-Q*y*y-R*x*x>=0n;});
}
let delta;
do{delta=0;
for(let p=0;p<T.length;p++)for(let q=p+1;q<T.length;q++)for(let s=q+1;s<T.length;s++){
 const i=T[p],j=T[q],k=T[s],old=[conf[i][j],conf[i][k],conf[j][k]],m=[0,0,0];if(old.every(z=>z!==3))continue;
 for(let a=0;a<2;a++)if(old[0]&(1<<a))for(let b=0;b<2;b++)if(old[1]&(1<<b))for(let c=0;c<2;c++)if(old[2]&(1<<c)&&okay(i,j,k,a,b,c)){m[0]|=1<<a;m[1]|=1<<b;m[2]|=1<<c;}
 if(m[0]!==old[0]){set(i,j,m[0]);delta++;}if(m[1]!==old[1]){set(i,k,m[1]);delta++;}if(m[2]!==old[2]){set(j,k,m[2]);delta++;}
}
phases.push(report());}while(delta);

let qRounds=[],certs=[],checked=0;
const cc=new Map;
function tMask(i,j,k){
 let key=i*2500+j*50+k;
 if(!cc.has(key)){let v=0;for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++)if(okay(i,j,k,a,b,c))v|=1<<(a+2*b+4*c);cc.set(key,v);}
 return cc.get(key);
}
function qgood(v,edges,pat){
 checked++;
 for(let t=0;t<2;t++){
   const [p,q,r,s]=v.map(i=>K[t].Kd[i]),[x,y,z,u,vv,w]=edges.map(([i,j],k)=>vectors[t][i][j][(pat>>k)&1]);
   const E=p*q*r*s-x*x*r*s-y*y*q*s-z*z*q*r-u*u*p*s-vv*vv*p*r-w*w*p*q+2n*(x*y*u*s+x*z*vv*r+y*z*w*q+u*vv*w*p)+x*x*w*w+y*y*vv*vv+z*z*u*u-2n*(x*u*w*z+x*vv*w*y+y*u*vv*z);
   if(E<0n)return false;
 }
 return true;
}
do{
 let count=0;
 for(let p=0;p<T.length;p++)for(let q=p+1;q<T.length;q++)for(let r=q+1;r<T.length;r++)for(let s=r+1;s<T.length;s++){
 const [i,j,k,l]=[T[p],T[q],T[r],T[s]], edges=[[i,j],[i,k],[i,l],[j,k],[j,l],[k,l]],old=edges.map(([a,b])=>conf[a][b]);
 if(old.every(a=>a!==3))continue;
 const masks=[tMask(i,j,k),tMask(i,j,l),tMask(i,k,l),tMask(j,k,l)];
 let forced=0,free=0,allow=new Array(6).fill(0);
 for(let b=0;b<6;b++){if(old[b]===3)free|=1<<b;else if(old[b]===2)forced|=1<<b;}
 let f=free;
 while(true){
 const x=forced|f;
 if((masks[0]>>( (x&3) + ((x&8)>>1))&1)&&
 (masks[1]>>( (x&1) + ((x&4)>>1)+((x&16)>>2))&1)&&
 (masks[2]>>( ((x&2)>>1)+((x&4)>>1)+((x&32)>>3))&1)&&
 (masks[3]>>( ((x&8)>>3)+((x&16)>>3)+((x&32)>>3))&1)&&qgood([i,j,k,l],edges,x)){
 for(let b=0;b<6;b++)allow[b]|=1<<((x>>b)&1);
 if (allow.every((w,b)=>w===old[b]))break;
 }
 if(f===0)break;f=(f-1)&free;
 }
 for(let b=0;b<6;b++)if(allow[b]!==old[b]){
   const [x,y]=edges[b];set(x,y,allow[b]);count++;certs.push({subset:[i,j,k,l],edge:[x,y],old,newValue:allow[b]});
 }
 }
 qRounds.push({count,counts:report()});
 if(!count)break;
}while(qRounds.length<8);
return {phases,qRounds,checked,certs};
}

const out=run();
if(String(out.phases)!=="138,1,681,171,2,647,171,2,647" ||
   JSON.stringify(out.qRounds)!=='[{"count":20,"counts":[191,2,627]},{"count":0,"counts":[191,2,627]}]' ||
   out.checked!==2332171) throw Error("census");
console.log(out.phases,out.qRounds,out.checked,out.certs);
```
