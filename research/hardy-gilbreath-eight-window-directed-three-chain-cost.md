# Joining three adjacent eight-return windows costs 2+1, not 1+2

Consider three full-bank passing eight-return words at starts 0, 1, and 2. On each adjacent seven-return overlap, count the choice-block digits at which the copies disagree. The two costs cannot both be one, and they cannot be **one then two**. The minimum total is **three**, attained in the order **two then one**. The three words need not share one common tape; the mismatches are what the cost measures. Prime phases are selected separately per window, as in the earlier seam census.

This extends the [oriented one-block seam theorem](https://github.com/eliottcassidy2000/math/blob/9779663dfa6ee4bc8478a675ed676510d78dfbf0/research/heraclitus-gilbreath-eight-seam-oriented-unique-fills.md): in the earlier word's one-based coordinates, a one-block disagreement is necessarily one of (block 9, 1→0), (block 30, 1→0), (block 30, 1→2). Every legal pair can therefore be classified by one of three types, but the types alone do not compose.

## Proof and explicit minimum

Fix the first seam to one of its three possibilities. On the second overlap, separate the copies of any two of its 35 shared digits, permitting them to disagree and requiring equality everywhere else. An overlap with fewer than two disagreements would also be covered by this test. The replay checks all 3·binom(35,2)=1,785 cases. None is possible with the full eight-bank constraints on each window. In particular a chain with costs (1,1) fails.

For the other orientation use these three words, in zero-based mixed-radix word IDs:

    37, 40, 77, 88, 14,100,85,28
    40, 41, 88, 14,101, 85,28,32
    38, 88, 14,101, 85, 28,32,24

The first seam disagrees at blocks 11 and 30, and the second at block 9, each in the earlier window's coordinates. Direct offset tests verify all three words. Since each adjacent seam must disagree somewhere, this also establishes the claimed global minimum and its direction.

The exact test keeps a separate variable for each side of an allowed seam, and shares one variable for all overlap digits forced to agree. Then attach the full bank's Cartesian phase boxes to the corresponding variables of each window. Projection never pools starts between windows or loses the identity of the shared digits. As a further check, even **every** incoming/outgoing pair of one-block seam types is locally possible on a valid middle word if the outer words are not specified; the obstruction shows up only when the actual outer neighbors must exist together.

## Replay

Generate `blocks` from the [five-block basis](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). Use `prepare` and `witness` from the [full-bank replay](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md), replacing its trailing checks with this script. A search cap is a failed verification, never an impossibility result. Endpoint checks test every nontrivial bank prime, and the preparation already verifies that the omitted trivial tests have a free phase.

```js
;(()=>{
const Hub=prepare(blocks,8),types=[[9,0],[30,0],[30,2]],D=[3,3,2,2,3],fm=i=>(1<<D[i%5])-1;
function loose(C){
 const m=C.length+1, U=Array.from({length:5*(m+7)},(_,i)=>fm(i)), map=[Array.from({length:40},(_,i)=>i)];
 let fixed=[];
 for(let t=1;t<m;t++){
  const P=map[t-1],Q=Array.from({length:40},(_,i)=>i<35?P[i+5]:5*t+i);
  for(const [a,v] of C[t-1]){
   const o=a-6;
   if(o<0||o>=35)throw Error("outside");
   const newIndex=U.length;U.push(fm(o));
   if(v!==null)fixed.push([P[o+5],1],[newIndex,v]);
   Q[o]=newIndex;
  }
  map.push(Q);
 }
 const whole=U.reduce((s,v,i)=>s|(BigInt(v)<<BigInt(3*i)),0n);
 const anchor=U.reduce((s,_,i)=>s|(1n<<BigInt(3*i)),0n),nz=v=>v!==0n&&((v|(v>>1n)|(v>>2n))&anchor)===anchor;
 let F=whole;for(const [i,j] of fixed){const t=BigInt(3*i);F&=~(7n<<t)|(1n<<BigInt(j+3*i));}
 if(!nz(F))return ["0",0];
 const banks=[[100000,[F]]];
 for(let t=0;t<m;t++){
  const Q=map[t],J=Q.map(p=>BigInt(3*p)),I=J.reduce((s,j)=>s|(7n<<j),0n),outside=whole&~I;
  for(const [p,H] of Hub.banks){
   const G=H.map(h=>J.reduce((s,j,i)=>s|(((h>>BigInt(3*i))&7n)<<j),outside)&F).filter(nz);
   if(!G.length)return ["0",0];
   if(!G.includes(F))banks.push([p+2000*t,[...new Set(G)]]);
  }
 }
 const w=witness({banks,whole:F,nz},200000);
 if(w[0]==="0"||w[0]==="cap")return w;
 const d=w[0].split("").reverse().map(x=>Math.log2(Number(x)&-Number(x)));
 const Ws=map.map(G=>Array.from({length:8},(_,j)=>G.slice(5*j,5*j+5).reduce((s,i,k)=>s*D[k]+d[i],0)));
 return [Ws,w[1]];
}


const ds=n=>D.map((d,i)=>Math.floor(n/D.slice(i+1).reduce((a,b)=>a*b,1))%d);
function diff(a,b){const A=a.flatMap(ds),B=b.flatMap(ds),out=[];for(let j=5;j<40;j++)if(A[j]!==B[j-5])out.push([j+1,A[j],B[j-5]]);return out;}
const O=blocks.reduce((S,B)=>S.flatMap(s=>B.map(x=>[...new Set([...s,...x])])),[[]]);
function verify(W){for(const T of W){const S=[...new Set(T.flatMap((i,j)=>O[i].map(x=>x+60060*j)))];for(const [p] of Hub.banks)if(new Set(S.map(x=>x%p)).size===p)throw Error("offset witness");}}
let tries=0;
for(const t of types)for(let a=6;a<=40;a++)for(let b=a+1;b<=40;b++){
 const [w]=loose([[t],[[a,null],[b,null]]]);
 if(w!=="0")throw Error("1+2 unexpectedly worked or search cap");tries++;
}
if(tries!==1785)throw Error("census");
const W=[[37,40,77,88,14,100,85,28],[40,41,88,14,101,85,28,32],[38,88,14,101,85,28,32,24]];
verify(W);
const A=diff(W[0],W[1]),B=diff(W[1],W[2]);
if(A.length!==2||B.length!==1)throw Error("witness length");
console.log({tries,A,B});
})();
```

This is a gluing theorem for finite sieve words, not a claim about actual consecutive-prime runs.
