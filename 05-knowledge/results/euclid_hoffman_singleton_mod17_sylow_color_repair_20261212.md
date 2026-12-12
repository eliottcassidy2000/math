# The 12-neighbor relation repairs the packet collision modulo 17

Let R be the 30-regular Hoffman–Singleton repair graph on switch triangles. The [visible/hidden spectral split](https://github.com/eliottcassidy2000/math/commit/4e6ea94bed35c2f1d62ffd8ccadc07c727fc6b1b) does not come from a polynomial in R over F_17: the visible eigenvalue -7 and hidden eigenvalue 10 collide. One can use [one more 17-adic digit](https://github.com/eliottcassidy2000/math/commit/14595ab0bae8c63f16ac00a3b1a84d232958b56e) if only linear polynomial reads are permitted. Alternatively, the collision is recoverable **without a second digit**, by one additional pair relation computed nonlinearly from the same reduced adjacency.

Take B, the 12-neighbor graph on repair pairs having exactly two common repair neighbors. The other 18 repair neighbors have one, so this relation is determined from R and R² even over F_17, by an entrywise equality test restricted to the support of R. It is the [Sylow common-line orbital](https://app.slack.com/archives/C0CR5PHT4LR/p1797070193856769). On the two colliding rational R-bands, its exact read is:
```
R=-7 (visible): B=-2, multiplicity 250.
R=10 (hidden):  B=2,6, multiplicities 126,105 respectively.
```
These eigenvalues are distinct modulo 17, so the residue collision is resolved.

## Two read formulas

Over F_17, let F=q(R)/q(10), where q(X) is the product of X-lambda over the six R eigenvalues other than -7 and 10. Its denominator is a unit and F projects onto their combined band. Then the visible part of that band is
```
(B-2I)(B-6I) F / 32.
```
Add the ordinary residue projectors onto the visible bands 2,5,30 to reconstruct the full visible projector.

More economically the full result is already a mixed polynomial of total degree **four**:
```
11I + 2R + B + R² + 10RB + 9B²
+ 14R³ + 5R²B + 3RB² + 9B³ + 9R⁴ + 7R³B          (mod 17).
```
Degree four is necessary in the two-generator polynomial model: the replay reduces all ten monomials of degree at most three on a root column and their span does not contain the target. The formula is not a pure polynomial in R, because the entrywise equality defining B is nonlinear.

## Certificate

The code first builds the packet graph from the unsigned triangle chart, verifies its physical transitivity and the rational R projectors, then uses the common-neighbor rule to build B. Integer projected columns certify B=-2 on the -7 band and (B-2I)(B-6I)=0 on the 10 band; the B trace there is 882, giving multiplicities 126 and 105. R and B commute (the rooted commutator is zero, and all operators are invariant under a transitive group, so this is the full check). The F_17 formula is also checked independently against the integral reduction of the rational projector. Finally elimination over F_17 finds the first mixed degree that spans that root column. All these equality checks extend to the entire graph by transitivity; the degree lower bound already follows on the single column.

```js

const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a);}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
 e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
 for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5);
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];
function walk(P,Q){if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const em=S.map(R=>R.reduce((s,i)=>s|bits[i],0n)),Y=S.map(R=>R.flatMap(i=>E[i]));
const vm=Y.map(R=>R.reduce((s,i)=>s|(1n<<BigInt(i)),0n));
const C=[],par=Array(350).fill(-1),Q=[0];par[0]=0;
for(const i of Q)for(let j=0;j<350;j++)if(pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 if(i<j)C.push([i,j,350+I.get(em[i]&em[j])]);
 if(par[j]<0){par[j]=1-par[i];Q.push(j);}
 if(par[i]===par[j])throw Error('parity');
}
if(S.length!==350||C.length!==1750||Q.length!==350)throw Error('chart size');

const B=Array.from({length:525},()=>[]);
for(const t of C)for(const i of t)for(const j of t)if(i!==j)B[i].push(j);
if(B.some(R=>R.length!==20||new Set(R).size!==20))throw Error('state adjacency');
const A2=C.map(t=>{
 const V=Array(525).fill(0);for(const i of t)V[i]=1;
 const mul=R=>B.map(S=>S.reduce((s,i)=>s+R[i],0));const U=mul(V),W=mul(U);
 const good=V.map((x,i)=>1+5*x+(5*U[i]-W[i])/2);
 if(good.some(x=>x!==0&&x!==1)||good.reduce((a,b)=>a+b,0)!==90)throw Error('patch');
 return C.flatMap((R,i)=>R.every(v=>good[v])?[i]:[]);
});
if(A2.some((R,i)=>R.length!==30||R.includes(i)||R.some(j=>!A2[j].includes(i))))throw Error('packet graph');
let p=Array(1750).fill(0);p[0]=1;
const refine=()=>{
 const D=new Map();let out=[];
 for(let i=0;i<1750;i++){
  const k=p[i]+':'+A2[i].map(x=>p[x]).sort((a,b)=>a-b).join(',');
  if(!D.has(k))D.set(k,D.size);out.push(D.get(k));
 }
 return [out,D.size];
};
for(let k=2;;){const [R,n]=refine();p=R;if(n===k)break;k=n;}
const q=1+Math.max(...p),V=Array.from({length:q},(_,i)=>p.indexOf(i)), sizes=p.reduce((a,b)=>{a[b]++;return a;},Array(q).fill(0));
const T=V.map(i=>A2[i].reduce((a,j)=>{a[p[j]]++;return a;},Array(q).fill(0)));
const Z=[];
let x=V.map(i=>i===0?1n:0n);
for(let i=0;i<=q;i++){Z.push(x.map(String));x=T.map(R=>R.reduce((s,a,j)=>s+BigInt(a)*x[j],0n));}
console.log({q,sizes,moments:Z.map(R=>R[0]).slice(0,15)});


const gg=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"].map(s=>s.match(/../g).map(x=>parseInt(x,36)));
const edgeId=new Map(E.map(([a,b],i)=>[a*50+b,i]));
const gs=gg.map(g=>E.map(([a,b])=>{const x=g[a],y=g[b],i=edgeId.get(50*Math.min(x,y)+Math.max(x,y));if(i===undefined)throw Error("automorphism");return i;}));

const stateId=new Map(em.map((m,i)=>[m,i]));
const triKey=([i,j,e])=>[Math.min(i,j),Math.max(i,j),e].join(',');
const triId=new Map(C.map((R,i)=>[triKey(R),i]));
const Ts=gs.map(g=>{
 const Q=S.map(R=>stateId.get(R.reduce((s,j)=>s|bits[g[j]],0n)));
 return C.map(([a,b,e])=>triId.get(triKey([Q[a],Q[b],350+g[e-350]])));
});
for(const g of Ts){
 if(new Set(g).size!==1750)throw Error('not a permutation');
 for(let i=0;i<1750;i++)if(A2[i].some(j=>!A2[g[i]].includes(g[j])))throw Error('not a graph automorphism');
}
const O=[0],seen=new Set(O);
for(const i of O)for(const g of Ts){const j=g[i];if(j===undefined)throw Error('tri perm');if(!seen.has(j)){seen.add(j);O.push(j);}}
if(O.length!==1750)throw Error('not transitive');
const eig=[-10n,-7n,-5n,0n,2n,5n,10n,30n];
let W=A2.map((_,i)=>BigInt(i===0));
for(const l of eig)W=A2.map((R,i)=>R.reduce((s,j)=>s+W[j],-l*W[i]));
if(W.some(Boolean))throw Error('not annihilated');
const residues=eig.map(l=>{
 let v=A2.map((_,i)=>BigInt(i===0)),den=1n;
 for(const m of eig)if(l!==m){v=A2.map((R,i)=>R.reduce((s,j)=>s+v[j],-m*v[i]));den*=l-m;}
 if((1750n*v[0])%den)throw Error('nonintegral multiplicity');
 return Number(1750n*v[0]/den);
});
console.log({transitive:O.length,eig:eig.map(String),residues});

function walks(i,L=4){let w=new Int32Array(1750);w[i]=1;const V=[];for(let k=1;k<=L;k++){
 const z=new Int32Array(1750);
 for(let u=0;u<1750;u++)if(w[u])for(const v of A2[u])z[v]+=w[u];
 V.push(z);w=z;
}return V;}
const w=walks(0),HH={};
for(const i of A2[0]){const k=w.map(a=>a[i]).join(',');HH[k]=(HH[k]||0)+1;}
console.log(HH);

const B12=A2.map((R,u)=>{
 const s=new Set(R);
 return R.filter(v=>A2[v].reduce((a,t)=>a+ +s.has(t),0)===2);
});
if(B12.some((R,i)=>R.length!==12||R.some(j=>!B12[j].includes(i))))throw Error("not B12");
const unit=A2.map((_,i)=>BigInt(i===0));
function spectral(l){
 let v=unit,den=1n;
 for(const m of eig)if(l!==m){v=A2.map((R,i)=>R.reduce((s,j)=>s+v[j],-m*v[i]));den*=l-m;}
 return [v,den];
}
const mul12=v=>B12.map(R=>R.reduce((a,i)=>a+v[i],0n));

const [r7]=spectral(-7n),[r10,den10]=spectral(10n);
const br7=mul12(r7),br10=mul12(r10),br102=mul12(br10);
if(br7.some((x,i)=>x!==-2n*r7[i]))throw Error("-7 band");
if(br102.some((x,i)=>x-8n*br10[i]+12n*r10[i]))throw Error("+10 band");
if(1750n*br10[0]!==882n*den10)throw Error("trace on +10");
const Bcol=mul12(unit),Rcol=A2.map((R,i)=>R.reduce((s,j)=>s+unit[j],0n));
if(mul12(Rcol).some((x,i)=>x!==A2[i].reduce((s,j)=>s+Bcol[j],0n)))throw Error("noncommute");
const mod=x=>(x%17+17)%17, mul=(A,v)=>A.map(R=>mod(R.reduce((s,j)=>s+v[j],0)));
const e0=unit.map(Number);
function proj(x,roots){
 let z=e0,den=1;
 for(const l of roots)if(l!==x){
  const a=mul(A2,z);z=a.map((r,i)=>mod(r-l*z[i]));den=mod(den*(x-l));
 }
 let k=1;while(mod(k*den)!==1)k++;
 return z.map(a=>mod(a*k));
}
const r17=[...new Set(eig.map(x=>mod(Number(x))))];
const F=proj(10,r17),BF=mul(B12,F),B2F=mul(B12,BF);
const E7=B2F.map((x,i)=>mod(8*(x-8*BF[i]+12*F[i]))); // inv(32)=8 mod17
const bands17=[2,5,13].map(x=>proj(x,r17)); // 30 == 13
const target=E7.map((x,i)=>mod(x+bands17.reduce((s,t)=>s+t[i],0)));

const num=[0n,912324000n,72698300n,-37537540n,-1715683n,344843n,9887n,-607n];
let py=unit.map(()=>0n);
for(let i=num.length-1;i>=0;i--)py=A2.map((R,u)=>R.reduce((s,j)=>s+py[j],num[i]*unit[u]));
let inv=1n;while(inv*(1799280000n/17n)%17n!==1n)inv++;
if(py.some((q,i)=>q%17n||mod(Number((q/17n)*inv%17n))!==target[i]))throw Error("projector mismatch");
const Bpow=[e0],mon=[];
for(let i=1;i<=8;i++)Bpow.push(mul(B12,Bpow.at(-1)));
for(let j=0;j<=8;j++){
 let v=Bpow[j];
 for(let i=0;i+j<=8;i++){mon.push([i,j,v]);v=mul(A2,v);}
}
mon.sort(([a,b],[c,d])=>a+b-c-d||b-d);
const piv=[];
for(const [i,j,u] of mon){
 const a=u.slice(), combo=new Map([[i+','+j,1]]);
 function sub(m,f){for(const [k,v] of m){const x=mod((combo.get(k)||0)-f*v);if(x)combo.set(k,x);else combo.delete(k);}}
 for(const [k,v,m] of piv){const f=a[k];if(f){for(let x=0;x<1750;x++)a[x]=mod(a[x]-f*v[x]);sub(m,f);}}
 const k=a.findIndex(Boolean);if(k<0)continue;
 let inv=1;while(mod(inv*a[k])!==1)inv++;
 for(let x=0;x<1750;x++)a[x]=mod(a[x]*inv);
 for(const [h,v] of combo)combo.set(h,mod(v*inv));
 piv.push([k,a,combo]);
 const r=target.slice(),sol=new Map();
 for(const [z,b,m] of piv){const f=r[z];if(f){for(let x=0;x<1750;x++)r[x]=mod(r[x]-f*b[x]);for(const [h,v] of m)sol.set(h,mod((sol.get(h)||0)+f*v));}}
 if(!r.some(Boolean)){console.log({deg:i+j,rank:piv.length,sol:[...sol].filter(x=>x[1])});break;}
}

```
