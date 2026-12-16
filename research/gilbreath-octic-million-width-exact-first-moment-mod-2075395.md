# Exact first moment and three simultaneous residues at the million-width frontier

At width 1,048,576 and hole start 96,768, each of the two frozen octic shapes (16,320) and (32,192) has a single subset of distinct flips with the eight prescribed slab counts and **exact first binomial moment**, matching moments 2–4 jointly modulo **2,075,395 = 5·7²·43·197**. This combines the exact-one-moment constraint of [the modulo-210 construction](https://github.com/eliottcassidy2000/math/blob/c9aae4a21587b106f7cbabd01caa69bbf462d3d6/research/gilbreath-octic-million-width-exact-first-moment-joint-modular-repair.md) with the larger staged aperture of [the all-modular construction](https://github.com/eliottcassidy2000/math/blob/d557039631b614fa20d6d44fc696ca3548adb6ad/research/gilbreath-octic-million-width-simultaneous-modulus-2268455.md). The new modulus is not a multiple of either old modulus. Moments 2–4 as integers remain open.

At each stage p with earlier modulus Q, reserve disjoint opposite swaps: move j to j+Q, and independently b+Q to b. Each individual swap stays within its own slab; the combined move preserves both slab counts and the first moment. For moment k the divided change is (D_Q(j)−D_Q(b))/Q, where D_Q(t)=binom(t+Q,k)−binom(t,k). It is integral since gcd(Q,k!)=1, and over F_p it is a first difference of a polynomial of degree k−1 when b≡j+1 mod p. For k=2,3,4 this gives degrees 0,1,2 with nonzero leading coefficients. Take starts j≡0,2,4 and b≡1,3,5. The Vandermonde bank is invertible, including at the second 7 digit, and using p−1 reserved gadgets per type suffices.

Fix the exact first moment *after reserving* all digit gadgets. Leave slab 3 (zero-indexed, no holes) entirely free of reservations. Pick the lowest available slots everywhere, then push selected slots to the right in the other slabs until the remaining needed sum falls within the clean slab's range. Each push there skips at most one slab's width, much less than the free slab's adjustment range. In the clean slab a uniform shift and a one-unit shift on a suffix attain every intermediate sum. The target is between the total minimum and maximum in both fixtures. Then the digit moves leave this equality unchanged.

The verified first moments are 3,302,993,564 and 3,102,832,264. Exact counts are 45,070 and 40,926. Stage swap counts and binomial moments are returned by the replay. This is frozen subset arithmetic only, not a prime-tape construction.

```js
const go=(data,ps)=>{
const B=131072,S=16384,h=48384, clean=3, C=(j,k)=>{j=BigInt(j);let r=1n;for(let u=1n;u<=k;u++)r=r*(j-u+1n)/u;return r};
const [x,z,c,d]=data,T=c.map((_,k)=>C(B,k+1)/2n+c.slice(0,k+1).reduce((s,v,i)=>s+BigInt(v)*C(h,k-i),0n));let quota=d.slice();for(let i=0,n=Number(T[0])-quota.reduce((x,y)=>x+y,0);i<n;i++)quota[i]++;
const targetQuota=quota.slice(), U=new Uint8Array(B);for(let j of [h,h+x/2,h+z/2,h+(x+z)/2])U[j]=3;let Q=1,stages=[];for(let p of ps){stages.push({p,Q,bank:[[],[],[]]});Q*=p;}
function pair(r,p,q,reverse){for(let j=r;j+q<B;j+=p){const k=j+q,i=j>>14;if(i!==k>>14||i===clean||U[j]||U[k]||quota[i]===0)continue;U[j]=reverse?2:1;U[k]=reverse?1:2;quota[i]--;return j;}return -1;}
for(const {p,Q:q,bank} of stages.slice().reverse())for(let l=1;l<=3;l++)for(let v=0;v<p-1;v++){const a=pair((2*l-2)%p,p,q,false),b=pair((2*l-1)%p,p,q,true);if(a<0||b<0)return {fail:[p,q,l,v,a,b]};bank[l-1].push([a,b]);}
let used0=0;for(let j=0;j<B;j++)if(U[j]===1)used0+=j;
const free=Array.from({length:8},(_,l)=>Array.from({length:S},(_,i)=>l*S+i).filter(j=>!U[j]));
if(free[clean].length!==S)throw Error("clean");let mins=0,maxs=0;
for(let l=0;l<8;l++){let r=quota[l],f=free[l];if(r>f.length)return {fail:"overfilled"};for(let i=0;i<r;i++){mins+=f[i];maxs+=f[f.length-1-i];}}
const target=Number(T[1])-used0;if(target<mins||target>maxs)return {fail:"moment1 infeasible",target,mins,maxs};
let left=target-mins,rb=quota[clean],room=rb*(S-rb);
for(let l=0;l<8;l++)if(l!==clean){let f=free[l],r=quota[l],idx=Array.from({length:r},(_,i)=>i);
for(let i=r-1;i>=0&&left>room;i--){let top=f.length-r+i;while(idx[i]<top&&left>room){left-=f[idx[i]+1]-f[idx[i]];idx[i]++;}}
for(let i of idx)U[f[i]]=1;
}
if(left<0||left>room)throw Error("balance");let shift=Math.floor(left/rb),rem=left%rb;
for(let j=0;j<rb;j++)U[clean*S+j+shift+(j>=rb-rem?1:0)]=1;
let V=Array(5).fill(0n);for(let j=0;j<B;j++)if(U[j]===1)for(let k=0;k<5;k++)V[k]+=C(j,k);
if(V[0]!==T[0]||V[1]!==T[1])throw Error("exact1");
let used=[];
for(const {p,Q:q,bank} of stages){const P=BigInt(p),L=BigInt(q),mod=x=>Number((x%P+P)%P),wrap=x=>(x%p+p)%p;
const diff=(a,b,k)=>C(a+q,k)-C(a,k)-C(b+q,k)+C(b,k);
let M=Array.from({length:3},(_,i)=>[...bank.map(([ab])=>{let d=diff(...ab,i+2);if(d%L)throw Error("div");return mod(d/L);}),(()=>{let d=T[i+2]-V[i+2];if(d%L)throw Error("carry");return mod(d/L);})()]);
for(let i=0;i<3;i++){let a=M.findIndex((r,j)=>j>=i&&r[i]);if(a<0)throw Error("rank");[M[a],M[i]]=[M[i],M[a]];let u=1;while(wrap(u*M[i][i])!==1)u++;M[i]=M[i].map(x=>wrap(x*u));for(let j=0;j<3;j++)if(j!==i){let b=M[j][i];M[j]=M[j].map((x,k)=>wrap(x-b*M[i][k]))}}
const cs=M.map(r=>r[3]);used.push(cs);
for(let i=0;i<3;i++)for(const [a,b] of bank[i].slice(0,cs[i])){if(U[a]!==1||U[a+q]!==2||U[b]!==2||U[b+q]!==1)throw Error("reuse");U[a]=2;U[a+q]=1;U[b]=1;U[b+q]=2;for(let k=2;k<5;k++)V[k]+=diff(a,b,k);}
}
let chk=Array(5).fill(0n),qc=Array(8).fill(0);for(let j=0;j<B;j++)if(U[j]===1){qc[j>>14]++;for(let k=0;k<5;k++)chk[k]+=C(j,k);}
if(qc.some((v,i)=>v!==targetQuota[i])||chk.some((v,i)=>v!==V[i])||V.some((v,i)=>(v-T[i])%BigInt(Q)))throw Error("verify");
return {Q,used,V:V.map(String),T:T.map(String),targetQuota};
};
const data=[[16,320,["-20466","-1714020","-92772195","-3740958335","-119954980578"],[10484,1965,2047,2048,2048,6425,13812,6238]],[32,192,["-24610","-1372024","-47298298","-1206163514","-24401017387"],[10970,688,625,1024,1024,5489,15360,5743]]];
for(const row of data) console.log(go(row,[5,7,7,43,197]));
```
