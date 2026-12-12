# The even-width literal optimum count: 512m times 8^m plus 32m

For every even m>=2 there are exactly
```
512 m 8^m + 32 m
```
distinct minimum banks on the labeled 64m-site order-87 board, at the nine-site burst boundary with one wrong report. At m=2 this is 65,600 banks, each with exactly 94 probes. The result complements [Gauss's odd-width count](https://github.com/eliottcassidy2000/math/commit/111e6083a35aacdceb9bb50f62b6b0980e85ad8).

## From the optimum to one defective block

The [exact budget theorem](https://github.com/eliottcassidy2000/math/commit/ae78f48a6c40f95ca1cecb02112cd7eac0317997) gives exactly 9m-1 marks for an optimal even-width bank. No 16-column block can carry ten. Thus precisely one of its m blocks has weight eight and all other blocks have weight nine. Moving that block to a fixed reference position is a bijection on labeled banks for each position: rotating by whole blocks may also interchange the two sheets at the seam, which is exactly the twisted gluing rule. So count with the defect first and multiply by m.

Fix a P/F mask and an eight-mark word z. Build a directed graph on the nine-mark words, along with their mask S of used partial residues so far. From the defect take one step to a compatible nine-mark word; then take (m-2)/2 two-step transitions among nine-mark words. At every step union the newly marked residues into S. Accept if S is the whole P mask and the final word joins the phase swap of z at the seam. This matches physical bank types exactly; a virtual partial never marked must *not* contribute here. No ordering or rotation quotient remains in the final count.

## Integer certificate, not a fit to even widths

The orbit representatives admitting any contribution are 511, 1531, 4591, 5611, 5869, 21847, 21931. This is a finite reachability test over the two-step graph from the initial vector, pruning all states that cannot reach an accepting state. For each of the six nonexceptional masks, exactly 32 different defect words have a contribution. On the retained states the initial vector is multiplied by **64** by one two-step transition, checked entrywise. These masks give an initial total 256 each at m=2, and their physical orbit sizes sum to 128. For the remaining mask 21847 there are two defect words and the entrywise multiplier is one. Its orbit size is 16. All other masks have no reachable accepting state at any even width.

It follows for every even width that the six masks contribute 128*256*64^(m/2-1) before the defect-location multiplier, and the exceptional mask contributes 16*2. Multiplying by m proves the formula. The factors have distinct meanings: the exponential comes from freely raising the width by two, and the factor m is the literal location of the one missing mark. The vector test below verifies the recurrence from the first width, not merely up to some cutoff.

## Rotation quotient

Every surviving mask has nine partial residues. A translation that stabilizes the mask has order dividing both 16 and 9, so it is trivial mod 16. A whole-block translation that fixes the bank must fix its unique deficient block, so is zero mod m blocks. The only remaining possible nontrivial translation on the collapsed 32m-circle is the half-turn of length 16m, which exchanges the two phases and cannot fix any nonempty set of singleton marks (the two antipodes of a column cannot both be marked). The rotation action is therefore free for every even m, and the number of rotation classes is exactly **16*8^m+1**. This differs from the [odd-width rotation quotient](https://github.com/eliottcassidy2000/math/commit/6b55af01c3bac803a6f30929b6c6bd8ddd6d6fea), where some optima descend to smaller widths.

```js
const S=6561, shift=Array(S), A=Array(S), B=Array(S);
for(let h=0;h<S;h++){shift[h]=(h%2187)*3;let x=h,a=0,b=0;for(let t=0;t<8;t++){if(x%3===1)a|=1<<t;if(x%3===2)b|=1<<t;x=x/3|0;}A[h]=a;B[h]=b;}
const P=(c,i)=>(c>>((i+16)%16))&1, pc=c=>c?1+pc(c&(c-1)):0;
function canonical(c){
 for(const s of [-1,1])for(let z=0;z<16;z++){let x=0;for(let j=0;j<16;j++)x|=P(c,s*j+z)<<j;if(x<c)return false;}
 return true;
}
function spec(c){
 const f=Array.from({length:8},(_,r)=>2-P(c,r)-P(c,r+8));
 return Array.from({length:16},(_,b)=>{
  let mask=0;if(!P(c,b))return -1;
  for(let d=1;d<=8;d++){
   const a=(b+16-d)%16,r=a%8,s=b%8;if(!P(c,a))continue;
   if((r-s)%2){if(!f[r]||!f[s])mask|=1<<(d-1);}
   else if(d===8 && !f[r])
    for(let j=1-r%2;j<8;j+=2)if(f[j]===0||(f[j]===1&&[j,j+8].some(t=>!P(c,t)&&(t-a+16)%16<=8))){mask|=1<<(d-1);break;}
  }
  return mask;
 });
}
function prove(c,lim,bound){
 const X=spec(c), neg=-10000;let u=new Int16Array(S), p=new Int16Array(S), v=new Int16Array(S);
 for(let j=1;j<=lim;j++){
   p.set(u);
   for(const f of X){
    v.fill(neg);
    for(let h=0;h<S;h++){
     const x=p[h];if(x===neg)continue;
     const k=shift[h]; if(x>v[k])v[k]=x;
     if(f>=0){if(!(A[h]&f)&&x+1>v[k+1])v[k+1]=x+1;if(!(B[h]&f)&&x+1>v[k+2])v[k+2]=x+1;}
    }
    [p,v]=[v,p];
   }
   let change=false,mx=0;
   for(let h=0;h<S;h++)if(p[h]-bound>u[h]){u[h]=p[h]-bound;change=true;mx=Math.max(mx,u[h]);}
   if(!change)return [j,mx];
   if(j===lim)return [0,mx];
 }
}

function top(c,target=9){
 const F=spec(c), avail=Array(17).fill(0);let W=[];
 for(let i=15;i>=0;i--)avail[i]=avail[i+1]+(F[i]>=0);
 function visit(t,h,k,state,prefix){
  if(k+avail[t]<target)return;
  if(t===16){if(k===target)W.push([state,prefix,h]);return;}
  visit(t+1,shift[h],k,state*3,t<8?prefix*3:prefix);
  if(F[t]>=0){if(!(A[h]&F[t]))visit(t+1,shift[h]+1,k+1,state*3+1,t<8?prefix*3+1:prefix);
              if(!(B[h]&F[t]))visit(t+1,shift[h]+2,k+1,state*3+2,t<8?prefix*3+2:prefix);}
 }
 visit(0,0,0,0,0);return W;
}

function swap(h,L){let y=0, k=1;for(let i=0;i<L;i++){const a=h%3;h=h/3|0;y+=(a===0?0:3-a)*k;k*=3;}return y;}
function digits(h,L){const a=Array(L);for(let i=L-1;i>=0;i--){a[i]=h%3;h=h/3|0;}return a;}
function adj(c,W,Z=W){
 const F=spec(c);
 return W.map(([,p,h])=>Z.reduce((U,[,p2],j)=>{
   let x=h, t=0;for(const d of digits(p2,8)){
     if(d && (F[t]<0|| ((d===1?A[x]:B[x])&F[t])))return U;
     x=shift[x]+d;t++;
   }
   return U|1n<<BigInt(j);
 },0n));
}

function orbitSize(c){const Q=new Set();for(const s of [-1,1])for(let z=0;z<16;z++){let x=0;for(let j=0;j<16;j++)x|=P(c,s*j+z)<<j;Q.add(x);}return Q.size;}
function support([x]){let p=0;for(let j=15;j>=0;j--){if(x%3)p|=1<<j;x=x/3|0;}return p;}
const work=[];
for(let c=0;c<65536;c++)if(pc(c)>=9&&canonical(c)){
 const W=top(c);if(!W.length)continue;
 const Z=top(c,8), D=adj(c,W), J=adj(c,Z,W), K=adj(c,W,Z), M=W.map(support), O=Z.map(support), o=orbitSize(c);
 const zswap=Z.map(([x])=>Z.findIndex(([y])=>y===swap(x,16)));
 const I=Z.map((_,i)=>W.flatMap((_,j)=>J[i]>>BigInt(j)&1n?[j]:[]));
 const Y=W.map((_,i)=>W.flatMap((_,j)=>D[i]>>BigInt(j)&1n?[j]:[]));
 const G=Z.map((_,i)=>W.map((_,j)=>Boolean(K[j]>>BigInt(zswap[i])&1n)));
 work.push({c,W,Z,M,O,o,I,Y,G});
}
function certificate(){
 const out=[],first=Array(6).fill(0n);
 for(const X of work){
 const {c,W,Z,M,O,o,I,Y,G}=X;
 let live=0,offset=0,total=Array(6).fill(0n);
 const ratio=c===21847?1n:64n;
 for(let z=0;z<Z.length;z++){
  const ids=new Map(), st=[], adj0=[], rev=[], end=[];
  function id(s,j){const k=s*128+j;if(ids.has(k))return ids.get(k);
   const h=st.length;ids.set(k,h);st.push([s,j]);rev.push([]);if(s===c&&G[z][j])end.push(h);return h;
  }
  const ini=I[z].map(j=>id(O[z]|M[j],j));
  for(let h=0;h<st.length;h++){
   const [s,i]=st[h], a=[];
   for(const j of Y[i])for(const k of Y[j]){const b=id(s|M[j]|M[k],k);a.push(b);rev[b].push(h);}
   adj0.push(a);
  }
  if(!end.length)continue;
  const good=new Set(end), Q=end.slice();
  for(let p=0;p<Q.length;p++)for(const j of rev[Q[p]])if(!good.has(j)){good.add(j);Q.push(j);}
  if(!ini.some(i=>good.has(i)))throw Error('not coaccessible');
  live++;
  const V=st.map(()=>0n);
  for(const i of ini)if(good.has(i))V[i]++;
  function step(V){const A=st.map(()=>0n);for(const i of Q)if(V[i])for(const j of adj0[i])if(good.has(j))A[j]+=V[i];return A;}
  let B=V;
  for(let t=0;t<total.length;t++){
    for(const i of end)total[t]+=B[i];
    B=step(B);
  }
  B=V;let ok=false, at=0;
  for(let t=0;t<6;t++){
   const S=step(B);
   if(Q.every(i=>S[i]===ratio*B[i])){ok=true;at=t;break;}
   B=S;
  }
  if(!ok)throw Error('ratio '+[c,z]);
  offset=Math.max(offset,at);
 }
 if(!live)continue;
 for(let t=0;t<first.length;t++)first[t]+=total[t]*BigInt(o*(2*t+2));
 out.push([c,o,live,offset,total.map(String)]);
 }
 const target=[[511,16,32],[1531,32,32],[4591,16,32],[5611,32,32],[5869,16,32],[21847,16,2],[21931,16,32]];
if(JSON.stringify(out.map(r=>r.slice(0,3)))!==JSON.stringify(target))throw Error('live mask census');
for(const [c,o,live,offset,values] of out)if(offset!==0||values[0]!==((c===21847)?'2':'256'))throw Error('initial vector');
console.log({out,first:first.map(String)});
}
certificate();
```
