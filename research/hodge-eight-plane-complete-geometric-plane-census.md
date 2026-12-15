# The eight explicit planes exhaust the geometric plane scheme

This is a geometric census for the [fixed eight-plane sextic](https://github.com/hodge-computer/sextics/blob/6076d97632ca3ddfb84c246c7964c66731ebf36b/data/eight-plane-configuration/instance.rec), **not** a certificate for its open (3,1) class. It completes the first-lift computation left in the [unramified quadratic descent](https://github.com/eliottcassidy2000/math/blob/c968b05a8e031a684aa6f08746b4f8d2053456ac/research/hodge-eight-plane-unramified-quadratic-descent.md). Every geometric plane is one of the eight sign choices Y_i=±sqrt(-1) X_i. The plane scheme is reduced and the planes have field of definition Q(i).

## Cover by four tested Hermitian graph charts

Over F25 the reduction is Fermat. Its planes are the maximal isotropic three-spaces for the Hermitian form h(x,y)=sum(x_i^5 y_i). Pair the original coordinates (X_i,Y_i) for i=0,1,2. In each pair take e_i=(1,2) and f_i=(3,-6), isotropic with pairing one over F5. Choose either e_i or f_i as the first direction in each pair. The eight resulting graph charts cover every maximal isotropic P:

* For any set J of coordinate pairs, the image of P under projection onto those pairs has dimension at least |J|; its kernel is isotropic in the nondegenerate Hermitian space of the other pairs, so has dimension at most 3-|J|.
* Apply the linear independent-representative criterion to the three pairs of restricted coordinate functionals on P. This gives a choice of one functional from each pair forming a basis. For completeness the criterion follows by induction on the number of pairs: if a nonempty proper subcollection is tight, solve it first and pass to the quotient by its span for the remaining pairs. If no proper subcollection is tight, pick any nonzero functional in the last pair and quotient by it, which reduces the rank of every remaining subcollection by at most one. Either way the rank inequalities persist.
* The involution Y↦−Y preserves the pinned polynomial and swaps the choices e_i and f_i in every pair, up to a unit. It pairs a chart with its complementary chart, so four suffice.

On each chart the normalized matrix is the graph of a skew-Hermitian H: H_ji=−H_ij^5, with diagonal entries of trace zero. Thus each chart has 5^9=1,953,125 residue matrices, not necessarily disjoint from other charts. The e_i and f_i integers above specify concrete lifts into (Z/25)[s]/(s²−2).

## What is tested modulo 25

For each residue H, substitute the lifted linear forms into F. A first-order graph correction changes precisely the nine slots u_i^5 u_j (the derivative is injective there). Thus all nineteen other sextic coefficients must vanish modulo 25, and their vanishing is independent of the chosen lift. The [earlier descent](https://github.com/eliottcassidy2000/math/blob/c968b05a8e031a684aa6f08746b4f8d2053456ac/research/hodge-eight-plane-unramified-quadratic-descent.md) proves uniqueness of a geometric lift and reduction to F25. The eight sign planes are exact solutions, so when each tested chart leaves only H=0, their complementary charts also leave just H=0. No higher lifts are required to exclude other planes.

To replay the first cut cheaply, use the coefficient of u_0^3 u_1^3, which ignores the last row of H and therefore the third diagonal. There are 5^8=390,625 tests at this stage per chart. Then check the coefficients of u_0^3 u_2^3 and u_1^3 u_2^3, and finally interpolate the full dehomogenization at u_2=1. The seven unit-separated nodes 0,1,2,3,4,s,1+s give valid Lagrange interpolation on degree-six polynomials in each variable.

The implementation tabulates the sextic value at fixed u and each of the 25^3 residue choices of the graph's f-like coordinate r. In combining two rows, the actual r need not be our chosen lift r_bar. The correction to a table entry before extracting coefficients is sum_i u_i^5(r_i-r_bar_i): at mod 5 the Fermat derivative in the f-like direction has pairing u_i^5 by hyperbolicity. The code cross-checks this correction on sampled first-pair evaluations by directly computing their unrounded values. The final tensor interpolation always evaluates the unrounded lifts directly.

## Results and independent exact containment check

| Swap mask | First-row-pair tests | Pass first pair | Complete graphs passing all three pairs | Pass all nineteen coefficients |
|---:|---:|---:|---:|---:|
| 0 | 390625 | 16510 | 140 | 1 |
| 1 | 390625 | 16121 | 159 | 1 |
| 2 | 390625 | 16337 | 185 | 1 |
| 3 | 390625 | 16324 | 132 | 1 |

Masks 0 to 3 swap subsets of the first two coordinate pairs. The third pair is not swapped, since the Y involution gives its complementary chart. A first-pair pass is a two-row record, while the next two columns count complete matrices. Each final survivor is the all-zero graph. The calculation examines four charts of 5^9 candidates each, with overlaps, covering all 2,363,256 distinct Hermitian residue planes via the involution. Separately exact BigInt rational substitution for all eight signed square-root choices gives zero in each coefficient of the original 236-term polynomial; this uses no congruence. For replay use Node.js on the following code, with the pinned instance text as the first argument. The public residue-certificate problem remains open.

```js
function censusQuad(inst,mask) {
const mod=(n,m)=>((n%m)+m)%m, enc=(a,b)=>mod(a,25)+25*mod(b,25);
const add=new Uint16Array(625*625), mul=new Uint16Array(625*625),neg=new Uint16Array(625),red=new Uint8Array(625),lift=new Uint16Array(25);
for(let x=0;x<625;x++){let a=x%25,b=(x/25)|0;neg[x]=enc(-a,-b);red[x]=a%5+5*(b%5);for(let y=0;y<625;y++){let c=y%25,d=(y/25)|0;add[625*x+y]=enc(a+c,b+d);mul[625*x+y]=enc(a*c+2*b*d,a*d+b*c)}}
for(let x=0;x<25;x++)lift[x]=x%5+25*((x/5)|0);
const A=(x,y)=>add[x*625+y],M=(x,y)=>mul[x*625+y],D=(x,y)=>A(x,neg[y]);
const pow=(x,e)=>{let t=1;while(e--)t=M(t,x);return t};
const inv=x=>{for(let z=0;z<625;z++)if(M(x,z)===1)return z;throw Error("nonunit")};
const words=inst.split("F: ")[1].split("\nA:")[0].split(/\s+\+\s+/);
const ids={X0:0,X1:1,X2:2,Y0:3,Y1:4,Y2:5};
const terms=words.map(t=>{let m=t.trim().match(/^(\d+)\*(.*?)(?:\/(\d+))?$/);if(!m)throw Error(t);let e=Array(6).fill(0);for(const z of m[2].matchAll(/([XY][012])(?:\*\*(\d+))?/g))e[ids[z[1]]]=+(z[2]||1);return [M(+m[1]%25,inv(+(m[3]||1)%25)),...e]}).filter(t=>t[0]);
const power=Array.from({length:625},(_,y)=>Array.from({length:7},(_,i)=>pow(y,i)));
const ev=(x)=>{let rs=0, p0=power[x[0]],p1=power[x[1]],p2=power[x[2]],p3=power[x[3]],p4=power[x[4]],p5=power[x[5]];
for(let a=0;a<terms.length;a++){const e=terms[a];let v=mul[625*e[0]+p0[e[1]]];v=mul[625*v+p1[e[2]]];v=mul[625*v+p2[e[3]]];v=mul[625*v+p3[e[4]]];v=mul[625*v+p4[e[5]]];v=mul[625*v+p5[e[6]]];rs=add[625*rs+v]}return rs};
function phys(u,g){let p=[];for(let i=0;i<3;i++){let v=u[i],w=g[i];
 if(mask>>i&1){p[i]=A(M(3,v),w);p[i+3]=D(M(2,w),M(6,v));}
 else{p[i]=A(v,M(3,w));p[i+3]=D(M(2,v),M(6,w));}}
 return p;}
const ts=[0,1,2,3,4,25,26],lc=[],li=[];
for(const t of ts){let co=[1],den=1;for(const u of ts)if(u!==t){const nc=Array(co.length+1).fill(0);for(let i=0;i<co.length;i++){nc[i]=A(nc[i],M(co[i],neg[u]));nc[i+1]=A(nc[i+1],co[i]);}co=nc;den=M(den,D(t,u));}li.push(co.map(q=>M(q,inv(den))));lc.push(li.at(-1)[3])}
const hv=[0,5,10,15,20], qi=(x)=>red[neg[pow(lift[x],5)]], conv=Array.from({length:25},(_,x)=>Array.from({length:25},(_,y)=>red[A(lift[x],lift[y])]));
function tabFor(u){
 let tab=ts.map((t,idx)=>{let ar=new Uint16Array(15625);for(let a=0;a<25;a++)for(let b=0;b<25;b++)for(let c=0;c<25;c++){
 const g=[lift[a],lift[b],lift[c]],uv=u(t), p=phys(uv,g);
 ar[a*625+b*25+c]=M(ev(p),lc[idx]);}
 return ar});
 return tab;
}
const table=tabFor(t=>[1,t,0]);
function pass(a,b,table,uv,assert=false){
 let v=0;
 for(let k=0;k<ts.length;k++){
   let t=ts[k], r=a.map((x,i)=>A(lift[x],M(t,lift[b[i]]))), sr=r.map(x=>red[x]);
   let y=table[k][sr[0]*625+sr[1]*25+sr[2]];
   const u=uv(t);
   for(let i=0;i<3;i++)if(u[i])y=A(y,M(M(lc[k],pow(u[i],5)),D(r[i],lift[sr[i]])));
   if(assert){const p=phys(u,r); if(y!==M(ev(p),lc[k]))throw Error("correction "+[a,b,k,y,M(ev(p),lc[k])]);}
   v=A(v,y);
 }
 return v===0;
}
const pass2=[];let n=0;
for(const a0 of hv)for(const b1 of hv)for(let a1=0;a1<25;a1++)for(let a2=0;a2<25;a2++)for(let b2=0;b2<25;b2++){
 const a=[a0,a1,a2],b=[qi(a1),b1,b2];
 if(pass(a,b,table,t=>[1,t,0],n%782===0))pass2.push([a,b]); n++;
}
const out=[],hist=[n,pass2.length,0];
const table2=tabFor(t=>[1,0,t]), table3=tabFor(t=>[0,1,t]);
for(const [a,b] of pass2)for(const c2 of hv){
 const c=[qi(a[2]),qi(b[2]),c2];
 if(!pass(a,c,table2,t=>[1,0,t])||!pass(b,c,table3,t=>[0,1,t]))continue;
 hist[2]++;
 const h=[a,b,c];
 const grid=ts.map(x=>ts.map(y=>{const u=[x,y,1]; const g=a.map((_,i)=>A(A(M(x,lift[a[i]]),M(y,lift[b[i]])),lift[c[i]]));return ev(phys(u,g));}));
 let ok=true;
 for(let i=0;i<=6;i++)for(let j=0;j<=6-i;j++){
 const k=6-i-j;if(Math.max(i,j,k)>=5)continue;
 let tot=0; for(let f=0;f<7;f++)for(let g=0;g<7;g++)tot=A(tot,M(grid[f][g],M(li[f][i],li[g][j])));
 if(tot){ok=false;break;}
 }
 if(ok)out.push(h);
}
return {hist,out,terms:terms.length};
}
const input = require("node:fs").readFileSync(process.argv[2], "utf8");
function verifyExactSigns(s) {
 const terms=s.split("F: ")[1].split("\nA:")[0].split(/\s+\+\s+/);
 if(terms.length!==236)throw Error("unexpected instance");
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 for(let h=0;h<8;h++){
  const coefficients=new Map();
  for(const t of terms){
   const m=t.trim().match(/^(\d+)\*(.*?)(?:\/(\d+))?$/);
   let a=BigInt(m[1]),b=BigInt(m[3]??1),e=[0,0,0],dy=0;
   for(const p of m[2].matchAll(/([XY])([012])(?:\*\*(\d+))?/g)){
    const j=+p[2],k=+(p[3]??1);
    e[j]+=k;
    if(p[1]==="Y"){dy+=k;if(k%2&&(h>>j&1))a=-a;}
   }
   if(dy%2)throw Error("non-even Y-degree");
   if(dy%4)a=-a;
   const [x,y]=coefficients.get(e.join())??[0n,1n];
   const u=a*y+x*b,v=b*y,g=gcd(u,v);
   coefficients.set(e.join(),[u/g,v/g]);
  }
  if([...coefficients.values()].some(([a])=>a!==0n))throw Error("nonzero restriction "+h);
 }
}
verifyExactSigns(input);
const expected=[[390625,16510,140],[390625,16121,159],[390625,16337,185],[390625,16324,132]];
for(const mask of [0,1,2,3]){
 const r=censusQuad(input,mask);
 if(r.terms!==180||JSON.stringify(r.hist)!==JSON.stringify(expected[mask])||
    r.out.length!==1||r.out[0].flat().some(Boolean))throw Error(JSON.stringify(r));
 console.log({mask,...r});
}
```
