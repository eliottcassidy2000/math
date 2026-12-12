# Exactly one reflection-fixed rotation class at every even optimum width

There is exactly one reflection-fixed rotation class of optimal even-width order-87 banks. Thus passing from rotations to all physical dihedral symmetries gives exactly **8·8^m+1** classes for every even m>=2, using [Hadamard's rotation count](hadamard_order87_even_literal_optimum_closed_count_20261212.md).

Use the effective mark circle of size 2L=32m. Every optimum has nine partial residues and one unmarked partial column. Normalize that missing column to zero modulo L. Reflections fixing it are x->-x and x->L-x. The other fixed column modulo L is H=L/2, at the same residue since m is even. H must be marked, excluding the first reflection because it exchanges the phases there. The second reflection must be the axis. The only rotations retaining the missing column are identity and half-turn, so choose the lower-phase mark at H to normalize the rotation class uniquely.

Now choose the half-word on [0,H] with endpoints 0 and +. Across 0 the continuation is v[-i]=Jv[i], and across H it is v[H+i]=v[H-i]. It has an eight-mark initial block followed by m/2-1 nine-mark ordinary blocks. The partial mask must contain residue zero and be invariant under residue negation. The ordinary rules are Hadamard's local pair conflicts; the only new tests are pairs of distance at most eight touching or crossing the two reflection centers.

The finite integer replay checks that, after removing states unable to reach the right reflection, the initial ordinary-block vector is fixed by one more block. There is exactly one initial completion at m=2 and exactly one at every larger even width, all for partial mask 43691. At m=2 the initial block (0,+,-)=(0,1,2) is 0101010102020202. Thus the involution on 16·8^m+1 rotation classes has one fixed point, as claimed.

```js
const S=6561, shift=Array(S), A=Array(S), B=Array(S);
for(let h=0;h<S;h++){shift[h]=(h%2187)*3;let x=h,a=0,b=0;for(let t=0;t<8;t++){if(x%3===1)a|=1<<t;if(x%3===2)b|=1<<t;x=x/3|0;}A[h]=a;B[h]=b;}
const P=(c,i)=>(c>>((i+16)%16))&1, pc=c=>c?1+pc(c&(c-1)):0;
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



function bcheck(F,at,val){
 for(let j=-7;j<=8;j++)for(let i=-8;i<j;i++){
  if(i>0||j<0||j-i>8)continue;
  if(val(i)!==0&&val(i)===val(j)&&((F[(at+j+16)%16]>>(j-i-1))&1))return false;
 }
 return true;
}
const out=[];
for(let c=1;c<65536;c+=2)if(pc(c)===9&&Array.from({length:16},(_,j)=>j).every(j=>P(c,j)===P(c,-j))){
 const F=spec(c), W=top(c), Z=top(c,8).filter(([x])=>{
  const d=digits(x,16);if(d[0])return false;
  return bcheck(F,0,i=>i>=0?d[i]:(d[-i]?3-d[-i]:0));
 });
 const right=([x])=>{const d=digits(x,16);return bcheck(F,0,i=>i===0?1:d[16-Math.abs(i)]);};
 const Y=adj(c,W), D=adj(c,Z,W);
 let x=W.map((_,j)=>D.reduce((s,b)=>s+((b>>BigInt(j))&1n),0n));
 const step=x=>W.map((_,j)=>x.reduce((s,a,i)=>s+(((Y[i]>>BigInt(j))&1n)?a:0n),0n));
 let yes=W.map(right);
 const live=new Set(W.flatMap((_,i)=>yes[i]?[i]:[]));
 for(const j of live)for(let i=0;i<W.length;i++)if((Y[i]>>BigInt(j))&1n)live.add(i);
 x=x.map((a,i)=>live.has(i)?a:0n);

 const z=step(x).map((a,i)=>live.has(i)?a:0n);
 if(!z.every((a,i)=>a===x[i]))throw Error("not a fixed vector");
 const first=Z.filter(right).length;
 const next=x.reduce((s,a,i)=>s+(yes[i]?a:0n),0n);
 if(first||next)out.push([c,first,next.toString()]);
}
if(JSON.stringify(out)!=='[[43691,1,"1"]]')throw Error('reflection census');
console.log(out);

```
