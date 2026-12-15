# The eight-plane coupled mod-25 screen: only the radial direction survives mixed pairing

For the [pinned eight-plane sextic](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec), write x=X0, y=Y0, z=(X1,X2,Y1,Y2). Consider mod-five denominator seeds D=Σ F_i S_i supported on the four unmarked derivatives, i.e. i ranges over z, with S_i parity chosen to make D even. Assume all S_i vanish on x=y=0, so S=x L(z)+y M(z)+Q(x,y). This is an explicit hypothesis, **not** asserted for all coupled seeds.

By [Lagrange's unrestricted-numerator calculation](https://github.com/eliottcassidy2000/math/blob/00d3fbaab47bd71be0a4ae9cfa94ad82381864e2/research/hodge-eight-plane-mod25-koszul-invariant-lift.md), a necessary first-order obstruction is A Sᵀ(Hess F/5)S=0 in the ring modulo the fifth powers. In the colon quotient by A=x³y³ this is equivalent to

    Lᵀ G M = 0 in F₅[z]/(z_j⁵),    G=(Hess_z F/5)|_{x=y=0}.

Indeed x²=y²=0 in the colon quotient, and the defect is twice xy times this four-variable expression. The vector L acts by an arbitrary block-diagonal matrix on z with X,Y blocks of size two; M acts by an arbitrary off-diagonal matrix. Both coefficient spaces have dimension eight over F₅.

**Exact result.** The displayed obstruction vanishes if and only if M=0 or L is a scalar multiple of z. This identifies the zero set of this necessary obstruction on the specified branch. It does not promise a lift, nor exclude coupled seeds with some S_i nonzero on the unmarked plane.

## Why one mixed direction survives

Differentiated Euler gives (Hess F)·(x,y,z)=5∇F. Restriction to x=y=0, then division by 5 and reduction, gives Gz=(z_j⁵)_j. Thus z genuinely annihilates every M in the truncated ring: the exception is forced by the homogeneous geometry, not accidental enumeration.

To see there are no others, the replay below constructs the 32 × 8 matrix of M ↦ LᵀGM for each projective L. Of 97,656 L-lines, 97,655 have rank eight and the one radial line has rank zero. The coefficient count refers to this exact reduced problem, not to the space of all numerators. It is the coupled follow-up to the [single-coordinate marked-axis split](https://github.com/eliottcassidy2000/math/blob/3845d11b2a864b00e84ab8b5c032904c5566a57e/research/hodge-eight-plane-mod25-mixed-axis-branches.md), where no nonzero radial L can occur.

## Standalone replay

Save this block as a Node.js file, and place the pinned instance.rec next to it.

~~~js
const fs=require("node:fs"), assert=require("node:assert/strict");
const raw=fs.readFileSync("instance.rec","utf8").split("F: ")[1].split("\nA:")[0].replace(/\s+/g,"");
const names=["X0","X1","X2","Y0","Y1","Y2"], K=[1,2,4,5];
const terms=raw.split(/(?=[+-])/).filter(Boolean).map(t=>{
  const [l,d="1"]=t.split("/"),e=Array(6).fill(0); let c=1;
  for(const f of l.split(/(?<!\*)\*(?!\*)/)){
    if(/^[+-]?\d+$/.test(f))c=+f;
    else { const [v,k="1"]=f.split("**"); e[names.indexOf(v)]=+k; }
  }
  const inv=Array.from({length:25},(_,j)=>j).find(j=>+d*j%25===1);
  assert.ok(inv);
  return [e,(c*inv%25+25)%25];
});
assert.equal(terms.length,236);
const L=K.flatMap(i=>K.filter(u=>(u>=3)===(i>=3)).map(u=>[i,u]));
const M=K.flatMap(i=>K.filter(u=>(u>=3)!==(i>=3)).map(u=>[i,u]));
const rows=new Map();
for(const [a,[i,u]] of L.entries())for(const [b,[j,v]] of M.entries())for(const [e,c] of terms){
  if(e[0]||e[3]||!e[i]||e[j]<(1+(i===j)))continue;
  const d=c*e[i]*(e[j]-(i===j))%25;
  if(!d)continue;
  assert.equal(d%5,0);
  const f=K.map(k=>e[k]-(k===i)-(k===j)+(k===u)+(k===v));
  if(f.some(x=>x<0||x>=5))continue;
  const key=f.join("");
  if(!rows.has(key))rows.set(key,new Int8Array(64));
  rows.get(key)[8*a+b]=d/5; // for each (a,b,f) there is a unique source monomial
}
const T=Array.from(rows.values(), v=>Array.from(v)), N=T.length;
assert.equal(N,32);
const banks=L.map((_,a)=>Array.from({length:5},(_,d)=>T.flatMap(v=>v.slice(8*a,8*a+8).map(x=>d*x%5))));
const inv=[0,1,3,2,4], w=new Int8Array(8*N), dims={};
for(let f=0;f<8;f++)for(let k=0;k<5**(7-f);k++){
  const s=L.map((_,a)=>a<f?0:a===f?1:Math.floor(k/5**(a-f-1))%5);
  w.set(banks[f][1]);
  for(let a=f+1;a<8;a++)if(s[a]){
    const b=banks[a][s[a]]; for(let t=0;t<w.length;t++)w[t]+=b[t];
  }
  for(let t=0;t<w.length;t++)w[t]%=5;
  let r=0;
  for(let u=0;u<8;u++){
    let t=r; while(t<N&&!w[8*t+u])t++;
    if(t===N)continue;
    if(t!==r)for(let j=u;j<8;j++)[w[8*r+j],w[8*t+j]]=[w[8*t+j],w[8*r+j]];
    const m=inv[w[8*r+u]];
    for(t=r+1;t<N;t++)if(w[8*t+u]){
      const c=m*w[8*t+u]%5;
      for(let j=u;j<8;j++)w[8*t+j]=(w[8*t+j]+25-c*w[8*r+j])%5;
    }
    r++;
  }
  dims[r]=(dims[r]||0)+1;
  if(r!==8)assert.deepEqual(s,L.map(([i,u])=>+(i===u)));
}
assert.deepEqual(dims,{0:1,8:97655});
~~~

The next distinct calculation is to move outside the branch S(z,0,0)=0. The constant, x-linear and y-linear coefficients of the same colon-quotient Hessian already constrain that first unmarked packet; the mixed calculation above should be applied only after those constraints are accounted for.
