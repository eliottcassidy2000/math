# Two wrong parity replies: exact 5 / 11 / 13 Gilbreath read budgets

[Weil's shared-face deadline](https://github.com/eliottcassidy2000/math/blob/15b02aded0d040724bee393c13c69dcac3206245/research/weil-gilbreath-shared-face-deadline-optimal-linear-read.md) on consecutive primes from 223,831 to 224,449 has a single bad five-bit compressed coefficient word, 7, for certifying four hits by site 29. The actual word is 2. [Hadamard](https://github.com/eliottcassidy2000/math/blob/bb4ff892765ecbc376850b15d9c2318f5cd95f15/research/hadamard-gilbreath-noisy-single-exception-linear-read-budget.md) solved the one-wrong-reply version. With **up to two wrong replies**, and no repeated linear form along a path, the exact budgets are:

- **5 selected reads** for the actual word;
- **11 adaptive reads** in the universal worst case, by exact finite minimax;
- **13 fixed reads** for a universal bank, with an analytic lower bound.

For the selected certificate use masks 1,3,4,6,9. All separate 2 from 7. With at most two lies their majority suffices. Four or fewer reads cannot certify the actual word on every error history: its response ball and the bad word's response ball meet, as their distance is at most four. This also covers a chosen adaptive certificate: on a common transcript, answer alternately for the two hypotheses whenever their truthful replies disagree, using at most two errors for each within four reads.

## Fixed: the Fano residual rules out twelve

Subtract the known bad word's responses. For a fixed linear bank, every nonzero image has weight at least five; otherwise its two-error ball meets that of zero. Hence a bank of length at most twelve would give a binary [12,5,≥5] linear code, permitting zero padding for the lower bound.

Choose a minimum-weight codeword of weight w. Delete its support, leaving a four-dimensional residual; indeed the only possible kernel words on that support are it and zero. On each nonzero residual word the two lifts' inside weights sum to w, and either lift has total weight at least w. Thus the residual distance is ≥ceil(w/2). If w≥6, a four-dimensional distance-three code on at most six sites violates the disjoint radius-one ball bound. Hence w=5 and the residual is a [7,4,3] Hamming code: its three-bit parity-check columns must be the seven distinct nonzero vectors.

Choose the unique even-inside-weight lift of each residual word. This gives a linear five-bit shadow. Every one of the seven weight-three Fano lines must have shadow weight two, as its two lifts have inside weights two and three. Distinct lines meet in one point, making their residual difference weight four, so their shadows must be distinct. But the line words are the indicator vectors of the kernels of the seven nonzero linear forms on F₂³, restricted to the seven nonzero points. Each shadow coordinate is therefore an affine function of the line parameter, and has a count in {0,3,4,7} across the seven lines. Together the five counts total 14, so at most four are nonzero. Four shadow positions allow only six distinct weight-two shadows, a contradiction.

Length thirteen is attained by the five coordinate masks and checks 7,11,13,17,14,18,20,24. They are all distinct; the replay checks all 31 nonzero codewords.

## Adaptive: exact minimax with symmetry

Normalize the bad word to zero. Keep three sets of nonzero candidates according to 0,1,2 used errors, the error count of zero, and the used masks. Each question splits the candidates by its truthful answer and sends disagreements to the next error set. A branch terminates exactly when zero or all nonzero candidates are gone. The replay computes this recurrence with decreasing depth; it rules out depth ten (67,163 nontrivial state visits), then finds depth eleven with five initial coordinate reads and adaptive suffixes of lengths six, five and four for initial reply weights zero, one and two. We also run the resulting strategy on all 2,144 input/lie placements.

The only symmetry reduction is that any two masks outside the current query span are equivalent: a linear change of the dual vector space fixes every old query and carries one such mask to the other. Thus only the first unused outside mask needs trying. The distance prune is necessary along the future all-zero transcript, which zero can always give as long as it remains feasible: a nonzero candidate with b used errors must be forced to disagree at least 3−b more times along that branch. Memoization retains the used-mask set and never gives credit for rereads.

The Fano normalization parallels the older [Paley incidence recovery](https://github.com/eliottcassidy2000/math/blob/19121b25b78d3273e07dcd012cac430e89f2b7d5/research/weil-paley-elliptic-three-erased-trace-rows-and-odd-unicycles.md) in spirit: incidence supplies a restriction stronger than just counting masks. The model is a local robust decision after the binary plateau has been certified. It supplies no infinite prime-gap or renewal result.

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const m=5,N=1<<m,M=Array.from({length:N},(_,i)=>i),U=(~1)>>>0;
const masks=M.map(q=>M.reduce((a,x)=>(a|((pc(q&x)&1)<<x))>>>0,0)), all=0xfffffffe;
let visits=0, hits=0;
function solve(S,T,V,z,used,D,kcache){
 if(z>2||!(S|T|V))return [];
 if(D===0||S&&D<3||T&&D<2)return false;
 if(z===2&&D===1){if(S||T)return false;for(let q=1;q<N;q++)if(((used>>>q)&1)===0&&(V&~masks[q])===0)return [q,[],[]];return false;}
 const key=[S,T,V,z,used,D].join();if(kcache.has(key)){hits++;return false;}
 visits++;
 const Q=[];let span=1;for(let q=1;q<N;q++)if((used>>>q)&1){if((span>>>q)&1)continue;let v=span;for(let x=0;x<N;x++)if((span>>>x)&1)v|=1<<(x^q);span=v;}let outside=false;
 for(let q=1;q<N;q++)if(((used>>>q)&1)===0){if(!((span>>>q)&1)){if(outside)continue;outside=true;}const x=masks[q],y=~x;
  const a=[S&y,(T&y)|(S&x),(V&y)|(T&x)];let b=[S&x,(T&x)|(S&y),(V&x)|(T&y)];
  if(z===2)b=[0,0,0];
  const u=pc(a[0])*4+pc(a[1])*2+pc(a[2]),v=pc(b[0])*4+pc(b[1])*2+pc(b[2]);
  Q.push([q,a,b,u,v]);}
 Q.sort((a,b)=>Math.max(a[3],a[4])-Math.max(b[3],b[4])||a[3]+a[4]-b[3]-b[4]||a[0]-b[0]);
 for(const [q,a,b,u,v] of Q){const J=used|(1<<q);
  let x,y;if(u>=v){x=solve(...a,z,J,D-1,kcache);if(x===false)continue;y=solve(...b,z+1,J,D-1,kcache);if(y===false)continue;}
  else{y=solve(...b,z+1,J,D-1,kcache);if(y===false)continue;x=solve(...a,z,J,D-1,kcache);if(x===false)continue;}
  return [q,x,y];
 }
 kcache.add(key);return false;
}
const fail=solve(U,0,0,0,0,10,new Set());
if(fail!==false)throw Error("ten reads");
const used=M.filter(q=>q&&(q&(q-1))===0).reduce((s,q)=>s|(1<<q),0);
const opts=[];
for(let z=0;z<=2;z++){
 const a=[0,0,0];for(let x=1;x<32;x++){const i=pc(x^((1<<z)-1));if(i<=2)a[i]|=1<<x;}
 const T=solve(...a,z,used,6-z,new Set());if(T===false)throw Error(z);opts.push(T);
}
let tests=0;
for(let x=0;x<32;x++)for(let i=0;i<=11;i++)for(let j=i;j<=11;j++){
 if(i&&i===j)continue;const used=[];const read=q=>{if(used.includes(q))throw Error("repeat");used.push(q);const k=used.length;return (pc(q&x)&1)^+(i===k||j===k)};
 let s=0;for(let k=0;k<5;k++)s|=read(1<<k)<<k;
 let z=pc(s),out=true;if(z<=2){
  const I=Array.from({length:5},(_,k)=>k).sort((a,b)=>(s>>b&1)-(s>>a&1)||a-b);
  let v=opts[z];while(v.length){const [w,a,b]=v,q=I.reduce((u,k,l)=>u|((w>>l&1)<<k),0),bit=read(q);z+=bit;v=bit?b:a;}out=z>2;
 }
 if(out!==!!x||used.length>11)throw Error([x,i,j,used,out]);tests++;
}
const forms=[1,2,4,8,16,7,11,13,17,14,18,20,24];
if(new Set(forms).size!==13||M.slice(1).some(x=>forms.reduce((s,q)=>s+(pc(x&q)&1),0)<5))throw Error("fixed");
const local=[1,3,4,6,9];if(local.some(q=>!(pc(q&(2^7))&1)))throw Error("local");
if(tests!==2144)throw Error(tests);
console.log({tests,visits,hits});

```
