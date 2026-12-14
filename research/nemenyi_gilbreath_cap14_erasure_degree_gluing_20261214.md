# Six mixed taps: quadratic after the erasure is named, cubic to glue the charts

Consider the cap-14, mode-2 admissible strips of 58 labels and the trusted seven Rule 90 cells at depth 44 and offset 3, as in [Heraclitus's mixed-bit census](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md). ID `3i+b` means bit (b) of half-gap (i), zero-based. Set an erased bit to zero. The checksum encoder does not see the trusted block; the decoder knows the erasure index.

* The unique six-tap support is `3,4,78,90,165,166`. Each named erasure admits a quadratic checksum (also the no-erasure case); no named erasure admits an affine checksum on that support. The named-erasure degree result was also obtained with explicit formulas in [the parallel quadratic audit](https://github.com/eliottcassidy2000/math/blob/9eebf06556518f39bed4f9301eed91dc7cce4762/research/gilbreath_cap14_bit_erasure_quadratic_vs_linear_20261214.md).
* If the raw tap bits and the six one-hot erasure indicators must enter **one** polynomial, total degree **three** is necessary and sufficient on this support. In particular, having a quadratic solution for every named erasure does not imply a joint quadratic solution.
* On the eight-tap **erasure-blind** witness `3,4,41,78,90,102,165,166` from [Hardy](https://github.com/eliottcassidy2000/math/blob/3f4ab7cadb43dc1d5fe2146b0c856b266e4d7a8b/research/hardy_cap14_eight_taps_erasure_blind_nonlinear_checksum_20261214.md), degree three is exact **for that bank**. This does not exclude a different eight-tap bank with a quadratic blind rule. The eight-tap adaptive XOR result is a separate optimization over supports.

## Gluing test

For each collided pair (u,v), a candidate checksum must differ by 1 on their observed words. For named erasure e, let A_e(d) be the matrix of these pairwise differences of all squarefree monomials of degree at most d in the surviving bits. Constants vanish. Then local degree d is possible iff the all-ones vector is in the image of A_e(d).

A global polynomial of degree d on the one-hot domain has normal form P(x) + sum_e s_e Q_e(x), with deg P ≤ d and deg Q_e ≤ d−1. This follows by reducing idempotent Boolean powers and dropping every term containing two distinct indicators. Bits x_e are already zero on chart e; every degree-d term of a restriction must come from the same P. Equivalently, solve a single linear system for the shared degree-d coefficients: for each e their residual must vanish in the quotient by im A_e(d−1), with the *entire* residual required to vanish on the no-erasure chart after the shared lower-degree part has also been included. The literal joint system below keeps that lower-degree part as explicit variables. For a clean alternative formulation, use the shared P of all degrees, require A_none(d)P=1, and test the quotient condition for every e.

The upper bound d+1 is general: use P equal to the no-erasure polynomial and Q_e equal to the difference between the local degree-d solution and its restriction. The example realizes the gap 2→3. If the indicator is entirely absent the whole factorization must instead respect the restriction maps, with no local correction terms.

The [older four-column Hadamard/Fourier sidecar](https://github.com/eliottcassidy2000/math/blob/6b26d73e1b255b52b9a168c48c45a80008453ca7/01-canon/theorems/THM-3396-four-bit-pairwise-independent-fourier-cone.md) is the motivating unrelated carrier: all quadratic moments can agree while cubic and quartic interactions still distinguish the full four-column packet. Here the obstruction is an exact inconsistent degree-two system, not a claim of equivalence with the Fourier cone. This also clarifies which seam data would have to be retained in the marked Chan–Pak and Frobenius chart analogy: a local certificate can have the same degree in all charts while no common certificate of that degree exists. No global descent or tournament realization follows. Nor does decoding the strip solve transport to the prime-2 wall; [predecessor transport already gives a counterexample for the reduced suffix decision](https://github.com/eliottcassidy2000/math/blob/78faee0589e7900dc1eb0452d3b53a432535c10c/research/gilbreath_cap14_suffix_hazard_predecessor_transport_20261214.md).

### Corollary: every polarized fill still needs a cubic at six taps

[Fermat's polarized blind checksum](https://github.com/eliottcassidy2000/math/blob/0320ff383f3eaa2e30e3d3e02ccee2f09aa0f473/research/fermat_gilbreath_cap14_polarized_blind_erasure_20261214.md) uses defaults 111000 or 000111 and attains degree three, even when the decoder does not know the erasure. The lower bound above applies to **every** choice of default bits: the polarized word is z_i=x_i+d_i s_i, an affine substitution in the zero-filled bits and indicators. A fixed quadratic in z would become a joint quadratic in (x,s), contradicting the replay. Thus polarization saves taps and hides the erasure information, but cannot save a degree on the unique optimal six-tap support.

## Exact replay (Node.js)

The enumerator is from the [original shape replay](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js); we reproduce the prefix. Tap minima here are subordinate to the stated fixed window and one retained bit.

```js
// Cap-14 mode-2 exact tap and conflict graph replay. Run with Node.js.
const P=[];
for(let p=2;p<=1100;p++) if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
function shapes(){
 const ps=P.filter(p=>3<=p&&p<=89), full=ps.map(p=>(1n<<BigInt(p))-1n);
 const bits=ps.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i)));
 const mask=ps.map(()=>1n), word=[0], count=[], out={56:[],57:[],58:[],59:[],60:[]};
 let nodes=0;
 function go(s,last){
  nodes++; const n=word.length;count[n]=(count[n]??0)+1;if(out[n])out[n].push(word.slice());
  if(n>=89)return;
  outer:for(let d=2;d<=14;d+=2){if(last!==null&&Math.abs(d-last)%3!==2)continue;const a=s+d,undo=[];
   for(let j=0;j<ps.length;j++){
    const u=mask[j]|bits[j][a%ps[j]];
    if(u===full[j]){for(let [k,v] of undo)mask[k]=v;continue outer;}
    if(u!==mask[j]){undo.push([j,mask[j]]);mask[j]=u;}
   }
   word.push(a);go(a,d);word.pop();for(let [j,v] of undo)mask[j]=v;
  }
 }
 go(0,null);
 if(nodes!==3051626||out[59].length!==18||out[60].length!==2||count.length!==61)throw Error("shape census");
 return out;
}




const S=shapes()[58], X=S.map(w=>w.slice(1).flatMap((v,i)=>{const g=(v-w[i])/2;return [g&1,g>>1&1,g>>2&1]})), F=new Map();
X.forEach((x,i)=>{let r=x.filter((_,j)=>j%3===0);for(let t=0;t<44;t++)r=r.slice(1).map((v,p)=>v^r[p]);const k=r.slice(3,10).join("");F.set(k,[...(F.get(k)||[]),i]);});
const E=[...F.values()].filter(x=>x.length===2), D=E.map(([a,b])=>X[a].flatMap((v,p)=>v===X[b][p]?[]:[p]));

const core=[3,4,165,166], free=X[0].map((_,i)=>i).filter(i=>!core.includes(i));
function sys(T,degree,erased,shared){
 const n=T.length,C=1<<n,tar=1n<<BigInt(C), basis=[];
 if(degree===0){
 const par=Array.from({length:C},(_,i)=>i),col=Array(C).fill(0);
 function get(u){if(par[u]===u)return [u,0];const [r,c]=get(par[u]);col[u]^=c;par[u]=r;return [r,col[u]];}
 for(const e of erased)for(const [a,b] of E){const z=i=>T.reduce((v,p,j)=>p===e?v:v|(X[i][p]<<j),0);const [r,c]=get(z(a)),[s,d]=get(z(b));if(r===s){if(c===d)return false;}else{par[r]=s;col[r]=c^d^1;}}return true;
 }
 const mons=Array.from({length:C-1},(_,i)=>i+1).filter(m=>m.toString(2).replace(/0/g,'').length<=degree);
 for(const e of erased)for(const [a,b] of E){
 const z=i=>T.reduce((v,p,j)=>p===e?v:v|(X[i][p]<<j),0),u=z(a),v=z(b);
 let w=mons.reduce((w,m,j)=>((u&m)===m)!==((v&m)===m)?w|(1n<<BigInt(j)):w,tar);
 for(let j=0;j<mons.length;j++)if((w>>BigInt(j))&1n){if(basis[j])w^=basis[j];else{basis[j]=w;w=0n;break;}}
 if(w===tar)return false;
 }return true;
}
const countSix=()=>{

function xor(T,ee){
 const base=[];for(const p of T)if(p!==ee){let v=C[p];while(v){const j=31-Math.clz32(v);if(!base[j]){base[j]=v;break;}v^=base[j];}}
 let v=(1<<E.length)-1;while(v){const j=31-Math.clz32(v);if(!base[j])return false;v^=base[j];}return true;
}
const C=X[0].map((_,p)=>E.reduce((z,[a,b],j)=>z|((X[a][p]^X[b][p])<<j),0));
let count=0,bipcount=0,quadcount=0,xorcount=0,univcount=0,ex={};
for(let i=0;i<free.length;i++)for(let j=i+1;j<free.length;j++){
 const T=[...core,free[i],free[j]].sort((a,b)=>a-b);count++;
 if(!T.every(e=>sys(T,0,[e])))continue;bipcount++;ex.bip??=T;
 if(T.every(e=>xor(T,e))){xorcount++;ex.xor??=T;}
 if(T.every(e=>sys(T,2,[e]))){quadcount++;ex.quad??=T;}
 if(sys(T,0,T)){univcount++;ex.univ??=T;}
}
return {count,bipcount,quadcount,xorcount,univcount,ex};

};
const degrees=()=>{

const six=[3,4,78,90,165,166], eight=[3,4,41,78,90,102,165,166];
function poly(T,D,ee,mode){
 const cols=[];
 for(let m=1;m<1<<T.length;m++)if(m.toString(2).replace(/0/g,"").length<=D)cols.push([m,-1]);
 if(mode)for(const e of T)for(let m=1;m<1<<T.length;m++)if((m&(1<<T.indexOf(e)))===0&&m.toString(2).replace(/0/g,"").length<D)cols.push([m,e]);
 const basis=[];
 for(const e of ee)for(const [a,b] of E){
  const z=i=>T.reduce((v,p,j)=>p===e?v:v|(X[i][p]<<j),0),u=z(a),v=z(b);
  let w=cols.reduce((w,[m,tag],i)=>(tag===-1||tag===e)&&(((u&m)===m)!==((v&m)===m))?w|1n<<BigInt(i):w,1n<<BigInt(cols.length));
  for(let i=0;i<cols.length;i++)if((w>>BigInt(i))&1n){if(basis[i])w^=basis[i];else{basis[i]=w;w=0n;break;}}
  if(w)return null;
 }
 let x=0n;for(let i=cols.length-1;i>=0;i--)if(basis[i]){
  let v=basis[i]>>BigInt(cols.length), b=basis[i]&x;while(b){b&=b-1n;v^=1n;}x|=v<<BigInt(i);
 }
 return cols.filter((_,i)=>x>>BigInt(i)&1n);
}
return {fixed:[1,2,3].map(d=>poly(eight,d,[-1,...eight],false)),joint:[2,3].map(d=>poly(six,d,[-1,...six],true)),local:[-1,...six].map(e=>[e,poly(six,2,[e],false)])};

};
const assert=(v)=>{if(!v)throw Error("verification failed")};
const c=countSix(), d=degrees();
assert(E.length===20&&[...F.values()].every(f=>f.length<=2));
assert(D.some(x=>x.join()==="3,4")&&D.some(x=>x.join()==="165,166"));
assert(c.count===13861&&c.bipcount===1&&c.quadcount===1&&c.xorcount===0);
assert(c.ex.quad.join()==="3,4,78,90,165,166");
assert(d.local.every(([e,p])=>p&&!sys([3,4,78,90,165,166],1,[e])));
assert(d.joint[0]===null&&d.joint[1]);
assert(d.fixed[0]===null&&d.fixed[1]===null&&d.fixed[2]);
// Replay each reported witness against the raw observations, not the row basis.
function verify(T,Q,ee){
 for(const e of ee)for(const [a,b] of E){
  const y=i=>{
   const z=T.reduce((w,p,j)=>w|((p===e?0:X[i][p])<<j),0);
   return Q.reduce((w,[m,tag])=>w^Number((tag===-1||tag===e)&&(z&m)===m),0);
  };
  assert((y(a)^y(b))===1);
 }
}
const T=[3,4,78,90,165,166], V=[3,4,41,78,90,102,165,166];
for(const [e,Q] of d.local)verify(T,Q,[e]);
verify(T,d.joint[1],[-1,...T]);verify(V,d.fixed[2],[-1,...V]);
console.log(c,d);
```
