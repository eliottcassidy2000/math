# Named four- and five-return window decks at nine and ten returns

The [eight-return deck](https://github.com/eliottcassidy2000/abstract-structures/blob/007e47c226343137ed3ca4033e1863fe5a3f7aca/abstract-concepts/gilbreath-eight-return-window-deck-interior-survival.md) is interior-only for both lengths. The [reopened nine- and ten-return languages](https://github.com/eliottcassidy2000/math/blob/79365894e2253718f3a3bb111c86b8322d35ef20/research/littlewood-gilbreath-hub-exact-reopened-nine-ten-counts.md) behave differently: four-return windows are still interior-only, but five returns can survive at a boundary. At nine it is the suffix, at ten the prefix.

In each row the entries are counts for zero-based starting slots in order. A short window is tested against its own complete depth-specific bank, not the long bank.

| Long depth | Short depth | Named slot counts | Any valid slot |
|---:|---:|---|---:|
| 9 | 4 | 0,0,641741184,6441177500,4711255564,0 | 11,794,174,248 |
| 9 | 5 | 0,22781208,26007360,364408864,8057664 | 421,255,096 |
| 10 | 4 | 0,17865306016,0,0,317646272,0,0 | 18,182,952,288 |
| 10 | 5 | 247445936,0,0,0,0,0 | 247,445,936 |

For each of these four rows **no tape has two passing slots**. This is stronger than recording nonzero individual slot counts. It does not assert that a tape cannot have both a passing four-window and a passing five-window.

## Replay

Use O as in the [global nine/ten replay](https://github.com/eliottcassidy2000/math/blob/79365894e2253718f3a3bb111c86b8322d35ef20/research/littlewood-gilbreath-hub-exact-reopened-nine-ten-counts.md). Build the long and short decision diagrams on a common coordinate list. Shift the short variable indices by five times the chosen starting slot before intersecting. The binomial inversion takes sums of intersections of t named slot events and recovers the number of tapes with exactly j passing slots; this preserves multiplicities, rather than deduplicating only the window words.

```js
function gen(m){const all=[],P=[];for(let p=2;p<=180*m+1;p++)if(P.every(q=>p%q)){P.push(p);if(p<17)continue;const R=Array.from({length:p},()=>[]);O.forEach((w,i)=>{const bad=new Uint8Array(p);for(const o of w)bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])R[r].push(i);}); const H=R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(h=>h.every(q=>q.length));if(H.length)all.push({p,H,n:H.reduce((s,h)=>s+h.reduce((z,q)=>z*q.length,1),0)});}return all.sort((a,b)=>a.n-b.n||a.p-b.p);}
function solve(L){
const D=Array.from({length:5*L},(_,i)=>[3,3,2,2,3][i%5]);
const qs=O.map((_,n)=>{let v=[];for(const d of [3,2,2,3,3]){v.unshift(n%d);n=Math.floor(n/d);}return v;});
const dict=new Map(),A=[null,null],idx=[D.length,D.length];
function node(i,C){if(C.every(x=>x===C[0]))return C[0];const k=i+":"+C.join();if(dict.has(k))return dict.get(k);const n=A.length;A.push(C);idx.push(i);dict.set(k,n);return n;}
let memo;
function apply(a,b,and){ if(a===b)return a;if(a>b)[a,b]=[b,a];if(a<2)return and?(a===0?0:b):(a===0?b:1);
const k=a+":"+b;if(memo.has(k))return memo.get(k);
const i=Math.min(idx[a],idx[b]);const out=node(i,Array.from({length:D[i]},(_,j)=>apply(idx[a]===i?A[a][j]:a,idx[b]===i?A[b][j]:b,and)));memo.set(k,out);return out;}
const countMemo=new Map;
function count(n,i=0){if(!n)return 0n;if(i===D.length)return 1n;const k=n+":"+i;if(countMemo.has(k))return countMemo.get(k);
const c=idx[n]===i?A[n].reduce((s,x)=>s+count(x,i+1),0n):BigInt(D[i])*count(n,i+1);countMemo.set(k,c);return c;}
function build(m){let all=gen(m), state=1, trace=[], roots=[];
for(const {p,H} of all){
let pstate=0;memo=new Map;
for(const h of H){
 let i=5*m,v=1;
 for(let j=m-1;j>=0;j--){
  const W=Array.from({length:5},()=>0);for(const w of h[j])qs[w].forEach((x,k)=>W[k]|=1<<x);
  if(W.reduce((s,x)=>s*((x&1)+((x>>1)&1)+((x>>2)&1)),1)!==h[j].length)throw Error("non-box");
  for(let k=4;k>=0;k--){i--;let mask=W[k];v=node(i,Array.from({length:D[i]},(_,j)=>mask&(1<<j)?v:0));}
 }
 pstate=apply(pstate,v,false);
}
roots.push([p,pstate]);memo=new Map;let both=apply(state,pstate,true);
if(both!==state)trace.push([p,String(count(both))]);state=both;
}
return state;}
function shifted(n,s,S=new Map()){if(n<2)return n;if(S.has(n))return S.get(n);let r=node(idx[n]+s,A[n].map(c=>shifted(c,s,S)));S.set(n,r);return r;}
function and(x,y){memo=new Map();return apply(x,y,true);}
const full=build(L),out={L,val:String(count(full)),S:{}};
for(const m of [4,5]){
 const base=build(m),vals=[],r=[];
 for(let i=0;i<=L-m;i++){let c=and(full,shifted(base,i*5));vals.push(String(count(c)));r.push(c);}
 let intersections=Array(r.length+1).fill(0n);
 function go(i,c,n){if(!c)return;if(i===r.length){intersections[n]+=count(c);return;}go(i+1,c,n);go(i+1,and(c,r[i]),n+1);}
 go(0,full,0);
 const coeff=intersections.slice();
 for(let n=r.length;n>=1;n--)for(let j=0,z=1n;j<n;j++,z=z*BigInt(n-j+1)/BigInt(j))coeff[j]-=z*coeff[n];
 if(coeff.some(x=>x<0n)||coeff.reduce((s,v,i)=>s+BigInt(i)*v,0n)!==vals.reduce((s,x)=>s+BigInt(x),0n))throw Error("binomial inversion");
 out.S[m]={vals,union:String(BigInt(out.val)-coeff[0]),degree:coeff.map(String)};
}return out;
}

const expected=[{"L":9,"val":"6151258763816","S":{"4":{"vals":["0","0","641741184","6441177500","4711255564","0"],"union":"11794174248","degree":["6139464589568","11794174248","0","0","0","0","0"]},"5":{"vals":["0","22781208","26007360","364408864","8057664"],"union":"421255096","degree":["6150837508720","421255096","0","0","0","0"]}}},{"L":10,"val":"493196637016","S":{"4":{"vals":["0","17865306016","0","0","317646272","0","0"],"union":"18182952288","degree":["475013684728","18182952288","0","0","0","0","0","0"]},"5":{"vals":["247445936","0","0","0","0","0"],"union":"247445936","degree":["492949191080","247445936","0","0","0","0","0"]}}}];
for(const z of expected)if(JSON.stringify(solve(z.L))!==JSON.stringify(z))throw Error('deck at '+z.L);
```

These are exact phase-compatibility results, not actual consecutive prime runs.
