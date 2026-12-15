# Twelve wheel checks certify the 248-gap strip by moving support

Keep the four anchors and ordered mod-56 marks of the [303-source certificate](https://github.com/eliottcassidy2000/math/blob/0813c0436ca3f657c0c7ef14f89c8bab8dedd7ca/research/gilbreath_248_guard_residue_span_coalescence_20261215.md). Reject multiples of three only at these twelve prime slots:
```
left  -162 -138 -123 -121 -59 -58 -55 -52 -48 -47
right   31  102
```
The 4,140 left lifts and 1,449 right lifts give **5,998,860** joint lifts. They all reproduce the entire depth-172 strip of the actual consecutive-prime fixture. Twelve is an upper bound, not a claim of minimum. No folded heights or comparison signs are input.

## Moving-support gluing

At each depth and separately for each side, mark every slot at which some one-sided lift differs from the baseline. If no input pair to any gate meets both sides' marks, every joint output equals either the baseline or its corresponding one-sided output: the gate sees at most one side's perturbation, so by induction its complete input pair is the same as in that side's isolated run. The resulting joint deviation is the sum of separately computed deviations. This applies to any deterministic two-input rule; it does not assert linearity when the two supports meet.

Here the one-sided first reset depths are at most 123 and 141 respectively. The moving envelopes share no gate through those resets, even though the initial supports are only 85 slots apart. Thus all joints reset by 141. The two side replays require only 5,589 single-side folds, followed by a scan of the moving marks.

## Exact fiber versus exact output

Recovering the original **96 lifts** needs exactly sixteen tested slots:
```
left  -164 -162 -139 -138 -123 -121 -59 -58 -55 -52 -48 -47
right   31   33  102  106
```
Remove any listed test while keeping all others and the count of increasing residue lifts increases, by exact monotone path counting. Hence any choice recovering the fiber must include it. Keeping exactly these tests gives counts 12 and 8, hence preserves that fiber. Other lifts can be composite at unchecked slots. This is finite arithmetic, not a uniform prime bound.

## Node.js replay

```js
const P0 = 191913031;
function isPrime(x) {
  if (x % 2 === 0) return x === 2;
  for (let q=3;q*q<=x;q+=2) if (x%q === 0) return false;
  return true;
}
const p=[];
for (let x=P0-10000;x<=P0+5000;x+=2) if(isPrime(x)) p.push(x);
const j=p.indexOf(P0);

function lift(T, M, wheel) {
  const N=T.length-1, r=[T[0]];
  for(let i=1;i<=N;i++) r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
  const K=(T[N]-r[N])/M;
  if(!Number.isInteger(K)||K<0)throw Error(K);
  const can=Array.from({length:N+1},()=>Array(K+1).fill(false));
  can[N][K]=true;
  for(let i=N-1;i>=0;i--) {
    let any=false;
    for(let k=K;k>=0;k--) {
      any=any || can[i+1][k];
      can[i][k]=any && wheel.every(q=>(r[i]+M*k)%q!==0);
    }
  }
  function* go(i,k,A) {
    if(i>N){yield A.slice();return;}
    for(let l=k;l<=K;l++) if(can[i][l]){
      A.push(r[i]+M*l);
      yield* go(i+1,l,A);
      A.pop();
    }
  }
  return [...go(1,0,[T[0]])];
}
function heights(T,d,w) {
  let row=T.slice(), prev;
  for(let t=1;t<=d;t++) {
    prev=row;row=row.slice(1).map((x,k)=>Math.abs(x-row[k]));
  }
  
  return {row,prev};
}
const lo=-10, hi=120, h=182, depth=172, M=56;
const A=p.slice(j-h,j+hi+1);


function selected(T,M,C){
 const N=T.length-1,r=[T[0]];for(let i=1;i<=N;i++)r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
 const K=(T[N]-r[N])/M,can=Array.from({length:N+1},()=>Array(K+1).fill(0n));can[N][K]=1n;
 for(let i=N-1;i>=0;i--){let s=0n;for(let k=K;k>=0;k--){s+=can[i+1][k];can[i][k]=!C.has(i)||(r[i]+M*k)%3?s:0n;}}
 function* go(i,k,v){if(i>N){yield v.slice();return}for(let l=k;l<=K;l++)if(can[i][l]){v.push(r[i]+M*l);yield* go(i+1,l,v);v.pop()}}
 return [can[0][0],()=>go(1,0,[T[0]])];
}

const fold=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
const ref=[A];for(let i=0;i<172;i++)ref.push(fold(ref.at(-1)));
const S=[
 [A.slice(0,h),-h,[-164,-162,-139,-138,-123,-121,-59,-58,-55,-52,-48,-47],[-162,-138,-123,-121,-59,-58,-55,-52,-48,-47],12n,4140n,123],
 [A.slice(h),0,[31,33,102,106],[31,102],8n,1449n,141]];
const envelopes=[];
for(const [T,off,exact,keep,N,Z,V] of S){
 const all=new Set(T.map((_,i)=>i).slice(1,-1));
 const mandatory=[...all].filter(i=>selected(T,56,new Set([...all].filter(j=>i!==j)))[0]>N);
 if(selected(T,56,all)[0]!==N||String(mandatory.map(i=>i+off))!==String(exact)||selected(T,56,new Set(mandatory))[0]!==N)throw Error("exact fiber");
 const [n,go]=selected(T,56,new Set(keep.map(i=>i-off)));
 if(n!==Z)throw Error("new fiber");
 const D=ref.map(r=>new Uint8Array(r.length));let max=0;
 for(const tape of go()){
  let r=off?tape.concat(S[1][0]):S[0][0].concat(tape),t=0;
  for(;t<=172;t++){
   let changed=false;for(let j=0;j<r.length;j++)if(r[j]!==ref[t][j]){D[t][j]=1;changed=true;}
   if(!changed)break;r=fold(r);
  }
  max=Math.max(max,t);
 }
 if(max!==V)throw Error("reset depth");
 envelopes.push(D);
}
const [L,R]=envelopes;
for(let t=0;t<172;t++)for(let j=0;j+1<L[t].length;j++)
 if((L[t][j]||L[t][j+1])&&(R[t][j]||R[t][j+1]))throw Error("mixed gate");
console.log("16 regenerate the input fiber; 12 certify the strip");

```
