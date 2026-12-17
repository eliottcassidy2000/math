# Robust reads of the twenty chess starts and a legal-history obstruction

Interpret the twenty starts as the legal White opening moves in standard chess (sixteen pawn moves and four knight moves). The [seven-line opening certificate](https://github.com/eliottcassidy2000/math/blob/ad462600b6384642ad458e1472f69ee51bcbf600/research/chess-opening-20-line-parity-seven-scan-bank.md) reads which opening occurred. The exact robustness costs are:

| Minimum report distance | Minimum distinct line reads | Guarantee |
|---:|---:|---|
| 1 | 7 | identify a clean opening |
| 2 | 12 | one known erasure |
| 3 | 17 | one unknown wrong line |
| 4 | 22 | one wrong line and one known erasure |

These are raw ranks, files and both diagonal families of the 8×8 binary board, not arbitrary pooled measurements. Distance five is impossible even with all 46 lines: a3 and b3 differ on only four. The static scan is related to the [rank-39 decomposition and literal convolution Nim game](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/05-knowledge/results/nim39_fraction_dynamics_20261210/CHESS-CLOCK-NIM.md), but it does not preserve the named legal continuations of chess.

## Covering certificate

For each pair of openings take its mask of differing lines. A distance-s bank must select at least s from each mask. Drop constant lines and redundant supersets of another mask, leaving 30 eligible lines and 103 inclusion-minimal pair constraints. In a partial selection, if any constraint has just enough available lines left, all are compulsory; if fewer, reject. The required counts of disjoint available masks add to a lower bound. For remaining branches choose an unsatisfied mask and enumerate the first of its available lines that the solution uses, excluding earlier tried lines on later branches. This is exhaustive. The replay also independently checks the selected banks on all 190 pairs.

Index files at x, ranks at 8+y, and the two diagonals at 16+x+y and 38+x−y (x,y start at zero). A one-error optimum is:

    8, 9, 10, 17, 18, 19, 20, 21, 22, 23, 38, 39, 40, 41, 42, 43, 44.

## A common legal-history alias for every opening

Fix any opening m. Write p for the White e-file unless m moved the e-pawn, in which case take the d-file. Let q be the other of d and e. The two histories are

    A: 1. m h6  2. p4 a6  3. p5 q5
    B: 1. m h6  2. p4 q5  3. p5 a6.

Here p4 then p5 are the selected White pawn's double and single pushes, and Black's q5 is a double push. The resulting positions have the same full piece diagram, White to move, the same castling rights and the same move counters (both last moves were pawn moves). White can capture p×q6 en passant in A but not B. [FIDE Laws, Article 3.7.3](https://handbook.fide.com/chapter/E012023) allow the capture only immediately after the opposing double push. The replay verifies legality and king safety for every one of the forty histories and checks their named reply discrepancy.

So even supplementing every binary line with the full piece identities, turn and move counters does not repair the missing history. The matrix-only description cannot preserve all named replies after any of these openings. This does not rule out a richer quotient retaining the game rules and history, nor does it establish or disprove a mutual fortress. The separate convolution game remains Nim under its specified move rule.

```js
console.log((()=>{

const M=[];
for(let x=0;x<8;x++)for(const y of [2,3])M.push([8+x,8*y+x]);
for(const [x,S] of [[1,[0,2]],[6,[5,7]]])for(const u of S)M.push([x,16+u]);
function lines(i){
 const x=i%8,y=i>>3;
 return [x,8+y,16+x+y,38+x-y].reduce((b,j)=>b^(1n<<BigInt(j)),0n);
}

const V=M.map(([x,y])=>lines(x)^lines(y));
const J=Array.from({length:46},(_,i)=>i).filter(i=>V.some(x=>x>>BigInt(i)&1n)&&V.some(x=>!(x>>BigInt(i)&1n)));
const B=J.map((x,i)=>1n<<BigInt(i)),I=new Map(B.map((v,i)=>[v,i])),ALL=(1n<<BigInt(J.length))-1n;
const pc=(z)=>{let a=0;while(z){z&=z-1n;a++}return a};
const allPairs=[];for(let a=0;a<20;a++)for(let b=a+1;b<20;b++){
 const d=V[a]^V[b];let u=0n;for(let i=0;i<J.length;i++)if(d>>BigInt(J[i])&1n)u|=B[i];allPairs.push(u);
}
const unique=[...new Set(allPairs)];const P=unique.filter(x=>!unique.some(y=>x!==y&&(x&y)===y)).sort((a,b)=>pc(a)-pc(b));
function opt(dist,maxsize){
 const counts=[],L=J.length;
 for(let budget=1;budget<=maxsize;budget++){
  let steps=0;const cache=new Set;
  function go(av,used,k){
   steps++;let rem=[],pick=0n,B=100;
   for(let x of P){const r=dist-pc(x&used);if(r<=0)continue;
    const u=x&av,m=pc(u);if(m<r||r>k)return;
    if(m===r){return go(av^u,used|u,k-m)}
    rem.push([u,r,m]);
    const s=(m-r)*8+m;
    if(s<B){B=s;pick=u}
   }
   if(!rem.length)return used;
   if(!k)return;
   let free=av,lower=0;
   rem.sort((a,b)=>(a[2]-b[2])||(b[1]-a[1]));
   for(const [u,r] of rem)if((u&free)===u){lower+=r;free^=u}
   if(lower>k)return;
   const key=(used<<BigInt(L))|av;if(cache.has(key))return;cache.add(key);
   const gain=new Int16Array(L);
   for(const [u] of rem)for(let d=u;d;d&=d-1n)gain[I.get(d&-d)]++;
   let options=[];for(let d=pick;d;d&=d-1n)options.push(d&-d);
   options.sort((x,y)=>gain[I.get(y)]-gain[I.get(x)]);
   let a=av;
   for(const q of options){
    a^=q;const z=go(a,used|q,k-1);if(z!==undefined)return z;
   }
  }
  const z=go(ALL,0n,budget);counts.push(steps);
  if(z!==undefined)return {dist,budget,lines:J.filter((_,j)=>!!(z&B[j])),counts,allMin:Math.min(...allPairs.map(pc)),L,small:P.length};
 }
 return {dist,counts};
}
const result=[opt(1,16),opt(2,22),opt(3,30),opt(4,36)];
if(result.map(o=>o.budget).join()!=="7,12,17,22")throw Error("minimum sizes");
for(const o of result){const mask=o.lines.reduce((a,j)=>a|(1n<<BigInt(j)),0n);
 for(let i=0;i<20;i++)for(let j=i+1;j<20;j++)if(pc((V[i]^V[j])&mask)<o.dist)throw Error("bad witness");
}
function board(){
 const b=Array(64).fill("."),w="RNBQKBNR";
 for(let x=0;x<8;x++){b[x]=w[x];b[x+8]="P";b[x+48]="p";b[x+56]=w[x].toLowerCase()}
 return b;
}
function white(x){return x!=='.'&&x===x.toUpperCase()}
function attack(b,s,w){
 const x=s%8,y=s>>3;
 for(let i=0;i<64;i++)if(b[i]!=='.'&&white(b[i])===w){
  const u=i%8,v=i>>3,dx=x-u,dy=y-v,ax=Math.abs(dx),ay=Math.abs(dy),p=b[i].toLowerCase();
  if(p==='p'&&ax===1&&dy===(w?1:-1))return true;
  if(p==='k'&&Math.max(ax,ay)===1)return true;
  if(p==='n'&&ax*ay===2)return true;
  if(i!==s&&((p==='b'||p==='q')&&ax===ay||(p==='r'||p==='q')&&(!ax||!ay))){
   let k=i+Math.sign(dx)+8*Math.sign(dy),closed=false;
   while(k!==s){if(b[k]!=='.'){closed=true;break}k+=Math.sign(dx)+8*Math.sign(dy);}
   if(!closed)return true;
  }
 }
 return false;
}
function step(b,i,j,w,last){
 const p=b[i],x=i%8,y=i>>3,u=j%8,v=j>>3,dy=w?1:-1;
 if(p==='.'||w!==white(p)||b[j]!=='.')throw Error("source");
 let capture=-1;
 if(p.toLowerCase()==='p'){
  if(x===u){const h=(v-y)*dy;if(h!==1&&!(h===2&&y===(w?1:6)&&b[i+8*dy]==='.'))throw Error("pawn step");}
  else {
   if(Math.abs(x-u)!==1||v-y!==dy||!last||last[1]!==y*8+u||Math.abs(last[0]-last[1])!==16||
    b[last[1]]!==(w?'p':'P'))throw Error("en passant not licensed");
   capture=last[1];
  }
 }else if(p.toLowerCase()!=='n'||Math.abs(x-u)*Math.abs(y-v)!==2)throw Error("knight step");
 b[i]='.';b[j]=p;if(capture>=0)b[capture]='.';
 if(attack(b,b.indexOf(w?'K':'k'),!w))throw Error("in check");
 return [i,j];
}
for(const start of M){
 const f=start[0]===12?3:4,g=7-f;
 const D=[48+g,32+g],A=[48,40],H=[55,47],U=[8+f,24+f],V=[24+f,32+f];let p=[];
 for(const flag of [true,false]){
  const b=board(),seq=[start,H,U,flag?A:D,V,flag?D:A];let last;
  seq.forEach(([i,j],k)=>{last=step(b,i,j,k%2===0,last)});
  p.push(b.join(''));
  let legal=true;try{step(b,32+f,40+g,true,last)}catch(e){if(e.message!=="en passant not licensed")throw e;legal=false}
  if(legal!==flag)throw Error("history collision failed");
 }
 if(p[0]!==p[1])throw Error("different placements");
}
return {result,historyCollisions:M.length};
})())
```
