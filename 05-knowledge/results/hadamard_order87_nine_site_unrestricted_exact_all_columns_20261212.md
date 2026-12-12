# Exact unrestricted order-87 nine-site budget at every width

For m>=2 columns per segment, correcting one wrong report after an arbitrary nine-site burst costs exactly
```
46m       if m is odd,
46m + 2   if m is even.
```
In particular m=2 needs 94 and m=3 needs 138. This upgrades the previously known template optimum to the unrestricted fixed-bank optimum. It concerns the signed phase decoder, not occurrence of prime runs.

Start from the [physical conflict graph and dead-segment elimination](https://github.com/eliottcassidy2000/math/commit/0a486e191c8a247ec46a9d64b7976848ce02683c). The baseline 64m pays for both comparison pairs at every column. A vulnerable singleton mark saves two probes. Each virtual P/F pattern is fixed across a run of m sixteen-column blocks, and the folded trit word must close with the two phases interchanged at its seam. Dead segments cost at least 48m and can be ignored when improving it.

## Finite certificate for a theorem at all widths

1. Discard type patterns with at most eight partial residues. Rotations and reflections of the physical circle preserve score, so choose a least mask under the dihedral action on the sixteen residues. This leaves 905 patterns.
2. Enumerate legal sixteen-trit words in each pattern, ignoring the two block boundaries. The within-block conflicts are the same-sheet local conflicts of the physical graph. **No word contains ten marks.** Only 51 patterns have nine-mark words, at most 84 such words in any one pattern. Thus no bank can save more than 18m probes, and a bank saving exactly 18m consists entirely of these top words.
3. For each top type, form a finite graph on its nine-mark words. A transition checks only the last eight trits of the first word and first eight of the next. The local rule is identical at every block boundary. A physical bank at the full saving exists iff there is a path of length m from some top word to its phase swap. This is a Boolean matrix power, not an asymptotic argument.
4. Iterate Boolean powers until the full relation repeats. Check the preperiod and a complete period: no even length admits the required phase swap, and whenever a repeated period admits it, that period has even length. Exactly 28 of the 51 types admit some twisted closure, all at odd lengths. Hence for even m at least one mark must be given up.

The upper proof enumerates only the fixed-width data; it never checks a list of physical m values and extrapolates.

## One fully explicit physical family attains both bounds

Take mask 511, so the partial residues are 0 through 8. Use the sixteen-trit word
```
1212121210000000
```
and its phase swap, alternating them across the m blocks. The unlike words join legally in either order. If m is odd, the seam interchanges phases and the closure is legal, giving 9m marks. If m is even, the seam compares the same word with itself; there is precisely one bad pair at this seam (residue 8 of the last block against residue 0 of the first). Delete the mark at residue 0 of the first block. This cannot create another conflict and leaves 9m-1 marks. Together with the global upper bound on savings this gives the formulas above.

## Replay of the fixed-width certificate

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

function top(c){
 const F=spec(c), avail=Array(17).fill(0);let W=[];
 for(let i=15;i>=0;i--)avail[i]=avail[i+1]+(F[i]>=0);
 function visit(t,h,k,state,prefix){
  if(k+avail[t]<9)return;
  if(t===16){if(k>9)throw Error('overfull block '+c);if(k===9)W.push([state,prefix,h]);return;}
  visit(t+1,shift[h],k,state*3,t<8?prefix*3:prefix);
  if(F[t]>=0){if(!(A[h]&F[t]))visit(t+1,shift[h]+1,k+1,state*3+1,t<8?prefix*3+1:prefix);
              if(!(B[h]&F[t]))visit(t+1,shift[h]+2,k+1,state*3+2,t<8?prefix*3+2:prefix);}
 }
 visit(0,0,0,0,0);return W;
}

function swap(h,L){let y=0, k=1;for(let i=0;i<L;i++){const a=h%3;h=h/3|0;y+=(a===0?0:3-a)*k;k*=3;}return y;}
function digits(h,L){const a=Array(L);for(let i=L-1;i>=0;i--){a[i]=h%3;h=h/3|0;}return a;}
function adj(c,W){
 const F=spec(c);
 return W.map(([,p,h])=>W.reduce((U,[,p2],j)=>{
   let x=h, t=0;for(const d of digits(p2,8)){
     if(d && (F[t]<0|| ((d===1?A[x]:B[x])&F[t])))return U;
     x=shift[x]+d;t++;
   }
   return U|1n<<BigInt(j);
 },0n));
}

let reps=0,topTypes=0,oddTypes=0,maxWords=0;
for(let c=0;c<65536;c++)if(pc(c)>=9&&canonical(c)){
 reps++;
 const W=top(c);if(!W.length)continue;
 topTypes++;maxWords=Math.max(maxWords,W.length);
 const E=adj(c,W), bit=W.map((_,i)=>1n<<BigInt(i));
 const tau=W.map(([a])=>W.findIndex(([b])=>b===swap(a,16)));
 if(tau.includes(-1))throw Error('swap');
 let Q=bit.slice(), seen=new Map(), hits=[];
 for(let t=0;;t++){
   const hit=Q.some((x,i)=>x&bit[tau[i]]);
   if(hit){if(t%2===0)throw Error('even twist '+c);hits.push(t);}
   const key=Q.join();
   if(seen.has(key)){
     const first=seen.get(key);
     if((t-first)%2&&hits.some(j=>j>=first&&j<t))throw Error('odd period '+c);
     break;
   }
   seen.set(key,t);
   Q=Q.map(x=>{let y=0n;for(let i=0;i<bit.length;i++)if(x&bit[i])y|=E[i];return y;});
 }
 if(hits.length)oddTypes++;
}
if(reps!==905||topTypes!==51||oddTypes!==28||maxWords!==84)throw Error('census');
const c=511,W=top(c),F=spec(c),E=adj(c,W),word='1212121210000000';
const j=W.findIndex(([a])=>digits(a,16).join('')===word);
const k=W.findIndex(([a])=>a===swap(W[j][0],16));
if(!(E[j]>>BigInt(k)&1n)||!(E[k]>>BigInt(j)&1n))throw Error('alternation');
const d=digits(W[j][0],16),bad=[];for(let i=8;i<16;i++)for(let j=0;j<8;j++){
  const D=16+j-i;if(D<=8&&d[i]&&d[i]===d[j]&&F[j]&(1<<(D-1)))bad.push([i,j]);
}
if(String(bad)!=='8,0')throw Error('bad seam');
console.log({reps,topTypes,oddTypes,maxWords,word,bad});

```
