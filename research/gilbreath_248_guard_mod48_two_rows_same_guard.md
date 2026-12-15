# Mod-48 raw chart certifies the guard without recovering its marked heights

Compare [Turing's mod-56 exact strip](https://github.com/eliottcassidy2000/math/blob/0813c0436ca3f657c0c7ef14f89c8bab8dedd7ca/research/gilbreath_248_guard_residue_span_coalescence_20261215.md) and [Weil's seven upper bounds plus exact pins](https://github.com/eliottcassidy2000/math/blob/a9bad258f325a7045d59aa9fbd6c3569fa4b7ef7/research/weil_gilbreath_248_guard_bidirectional_steps_eight_exact_marks.md). At the same 248 prime gap, take ordered residues modulo **48** at offsets −235 through +120, with exact anchors at −235,−182,−1,0,120. Their labels are 191908421,191909489,191912783,191913031,191914963 respectively. Keep increasing lifts avoiding multiples of 3,5,7,11,13,17. These are raw arithmetic observations; no earlier fold heights or exact signs are prescribed.

**All 120,960 admissible increasing lifts pass the 143 positive-depth cells of the stepped guard.** They give two entire depth-172 rows. The seven upper caps at +11,+43,+96,+97,+104,+106,+107 are exactly (56,24,6,6,8,6,6), attained simultaneously by the reference. In fact both rows are pointwise bounded above by the reference. But the supposed exact pins (+16,+17,+98) take either (6,8,4) or (2,0,0), so the named-pin sufficient criterion alone does not certify the wider raw fiber. Check the two joint rows, not their independent-coordinate envelope. This is a different observation trade-off (smaller modulus, larger wheel and domain, one extra anchor); it does not dominate the mod-56 exact reconstruction.

**Factorization and gluing.** In each interval between exact anchors an increasing lift has the unique form r_i+48k_i with nondecreasing integer k_i, where r starts at the exact left endpoint and takes least positive steps in the prescribed residue differences. The terminal k is fixed by span. Enumerating monotone paths with forbidden wheel classes gives 8 incoming collar lifts, 1260 left lifts, one marked gap, and 12 right lifts. On frozen reference contexts the incoming collar erases by depth 25 and the right lift by depth 37, while their nearest potentially changed slots are respectively 35 and 63 slots away from any left lift. Hence no intervening cone can contain changes from opposite sides before they erase. After the two resets, a combined lift has exactly the folded row of its left component on the reference outer context. The replay checks the left component rows and every guard cell. It does not test primality of alternate lifts or assume independent choices at the folded sites.

## Recovering the exact row, if desired, takes one more local test

Within this raw fiber the five admissible movements of the block −34,…,−31 are the five suffixes (length 0 through 4), each raised by 48. Each occurs in 252 left lifts. The alternate depth-172 row occurs **only** for the suffix of length two. That is exactly when the raw gap from −33 to −32 is 66 rather than 18, so one threshold bit there separates the two rows. Or screen just the raw label at −31 modulo 43: its shifted value is 191912311=43·4463077, and every altered folded row requires this shift. This second test discards other lifts too, but retains the reference and proves exact row recovery without extending the wheel everywhere.

## Exact replay
```js
const z=(()=>{const assert=b=>{if(!b)throw Error("fixture")};const P0 = 191913031;
function isPrime(x) {
  if (x % 2 === 0) return x === 2;
  for (let q=3;q*q<=x;q+=2) if (x%q === 0) return false;
  return true;
}
const p=[];
for (let x=P0-10000;x<=P0+5000;x+=2) if(isPrime(x)) p.push(x);
const j=p.indexOf(P0);
assert(p[j-1]===191912783);
function lift(T, M, wheel) {
  const N=T.length-1, r=[T[0]];
  for(let i=1;i<=N;i++) r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
  const K=(T[N]-r[N])/M;
  assert(Number.isInteger(K) && K>=0);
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

const A=p.slice(j-235,j+121),M=48,W=[3,5,7,11,13,17],T=lift(A.slice(0,54),M,W),L=lift(A.slice(53,235),M,W),R=lift(A.slice(235),M,W);
const F=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i])), ref=[A];for(let k=1;k<=172;k++)ref.push(F(ref.at(-1)));
const ups=[11,43,96,97,104,106,107], cap=Array(7).fill(0), pins=new Set, all=new Set, bad=new Map, qby={};
const G=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
const maxBy=Array(184).fill(0), support=(X,T,j)=>[...new Set(X.flatMap(y=>y.flatMap((v,i)=>v===T[i]?[]:[i+j])))].sort((a,b)=>a-b);
const sh=support(T,A.slice(0,54),-235),sl=support(L,A.slice(53,235),-182), sr=support(R,A.slice(235),0), dist=sr[0]-sl.at(-1);let max=0,hm=0;for(const h of T){let X=h.concat(A.slice(54)),t=0;while(!X.every((v,k)=>v===ref[t][k])){X=F(X);t++;if(t>100)throw Error('no head reset')}hm=Math.max(hm,t);}if(hm>=sl[0]-sh.at(-1))throw Error('head interaction');
for(const r of R){let X=A.slice(0,235).concat(r),t=0;while(!X.every((v,k)=>v===ref[t][k])){X=F(X);t++;if(t>100)throw Error("no right reset");}max=Math.max(max,t);}
if(max>=dist)throw Error('right interaction');let rowOther=null;const suffixCounts={};for(const l of L){let X=A.slice(0,53).concat(l,A.slice(235));for(let t=0;t<172;t++)X=F(X);
all.add(X.join());const shifts=l.slice(148,152).map((x,k)=>x-A[53+148+k]);const key=shifts.filter(x=>x===48).length;if(shifts.some((x,k)=>x!==(k>=4-key?48:0)))throw Error('suffix');suffixCounts[key]=(suffixCounts[key]??0)+1;if((X[79]===2)!==(key===2)||(l[150]-l[149]===66)!==(key===2))throw Error('selector');if(X.some((v,k)=>v!==ref[172][k]))rowOther=X;X.forEach((v,i)=>{maxBy[i]=Math.max(maxBy[i],v)});ups.forEach((j,i)=>cap[i]=Math.max(cap[i],X[j+63]));pins.add([16,17,98].map(j=>X[j+63]).join());
let t=0, fail=false;for(;t<=63;t++){
 for(let j=-63+t;j<=120;j++)if(t>=G(j)&&t<=Math.max(G(j),G(j-1))&&X[j+63-t]>4){const k=[j,172+t].join();bad.set(k,(bad.get(k)??0)+1);fail=true;}
 X=F(X);
}
qby[fail?"bad":"good"]=(qby[fail?"bad":"good"]??0)+1;
}
if(Object.values(suffixCounts).some(n=>n!==252)||Object.keys(suffixCounts).length!==5||A[204]+48!==43*4463077)throw Error('extra wheel mark');
return {T:T.length,L:L.length,R:R.length,dist,max,hm,headDist:sl[0]-sh.at(-1),anchors:[A[0],A[53],A[234],A[235],A.at(-1)],cap,pins:[...pins],all:all.size,bad:[...bad],qby,positiveCells:Array.from({length:63},(_,i)=>i+1).flatMap(t=>Array.from({length:184-t},(_,i)=>i-63+t).filter(j=>t>=G(j)&&t<=Math.max(G(j),G(j-1)))).length,raises:maxBy.flatMap((v,i)=>v<=ref[172][i]?[]:[[i-63,ref[172][i],v]]),different:rowOther?.map((v,i)=>v===ref[172][i]?null:i-63).filter(v=>v!==null)}
})();
if(z.T!==8||z.L!==1260||z.R!==12||z.hm!==25||z.max!==37||z.all!==2||z.positiveCells!==143||z.bad.length||z.raises.length||z.cap.join()!=="56,24,6,6,8,6,6"||z.pins.join(";")!=="6,8,4;2,0,0")throw Error("witness");
console.log(z);
```
