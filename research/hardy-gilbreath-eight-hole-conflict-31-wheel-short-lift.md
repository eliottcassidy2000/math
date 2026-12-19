# The same eight-hole conflict at a spread of 47,762,856,451,602,418

Keep the literal A,c,A,C,C tapes, eight named holes, and mod-97 shifts in [Parmenides's construction](https://github.com/eliottcassidy2000/abstract-structures/blob/c0f2b4034475354217944ea8b6059799352c0d2e/concepts/local-update-global-read/gilbreath-literal-five-block-eight-hole-conflict.md). In its independent exact verifier substitute
```js
const z=[0n,20369664923735496n,29286062738352420n,29478589149041158n,47762856451602418n];
```
The original verifier passes at every prime through 243. Modulo 97 all eight missing classes have their named private holes, and at every other prime the complete augmented board passes. The windows are disjoint. This is roughly 79.5 times shorter than [Riemann's 41-wheel lift](https://github.com/eliottcassidy2000/math/blob/2e8f0a4659dcfb5b0ca42bf920eec70616941785/research/riemann-gilbreath-eight-hole-conflict-shorter-lift.md), without changing the tapes or chosen holes.

The change is to freeze the old relative starts only through **31**, not 41, and at 97. All further primes are checked on each actual lift. For each block pick the nonnegative residue z_i below 31#·97; the search tries z_i+k_i·31#·97 for increasing starts whose successive gaps exceed 300. Within this frozen-residue chart there is no solution at last multiplier ≤2454, and the one displayed uses last multiplier 2455. This last claim is chart-specific; no global minimal spread or prime occurrence is implied.

## Replay of the restricted search

Prepend the six `X` arrays from the [dimension census](https://github.com/eliottcassidy2000/math/blob/5b545d156b90929ec3eb9ab381cdf29ca9ce899e/research/gilbreath-five-fence-roughness-dimension-census.md). The recursion prunes only when an already placed augmented block prefix fills the wheel at a nontarget prime. Such a residue cannot be reopened by appending blocks. The low-wheel primes are automatically safe by the retained base phase. The independent named-hole verifier linked above is a separate check.
```js
const P=Array.from({length:242},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
const T=[0,5,0,2,2], h=[0,2346030053736,2626695451380,4018959046228,5793662827078];
const s=[0,56,22,8,64], J=[[4,12],[2,282],[2,94],[1,162],[5,200],[4,168],[2,126],[3,162]];
function search(low,N,maxcalls){
 const Q=P.filter(p=>p<=low).reduce((m,p)=>m*p,1),M=Q*97;
 const z0=h.map((x,i)=>Array.from({length:97},(_,j)=>x%Q+j*Q).find(z=>z%97===s[i]));
 const pp=P.filter(p=>p>low&&p!==97);
 const F=pp.map(p=>(1n<<BigInt(p))-1n);
 const B=T.map((t,i)=>pp.map((p,k)=>{
  const x=[...X[t],...J.filter(([j])=>j===i+1).map(z=>z[1])].reduce((m,x)=>m|1n<<BigInt(x%p),0n);
  return Array.from({length:p},(_,j)=>((x<<BigInt(j))|(x>>BigInt(p-j))) & F[k]);
 }));
 const C=T.map((t,i)=>Array.from({length:i?N:1},(_,k)=>{
  const z=BigInt(z0[i])+BigInt(k)*BigInt(M);return [z,pp.map((p,j)=>B[i][j][Number(z%BigInt(p))])];
 }));
 let calls=0,pre=[];
 function rec(i,u,last){
  if(i===5)return pre.slice();
  for(const [z,a] of C[i]){
   if(z<=last+300n)continue;
   if(++calls>maxcalls)return;
   let v=[],j=0;for(;j<pp.length;j++){const w=u[j]|a[j];if(w===F[j])break;v.push(w);}
   if(j<pp.length)continue;
   pre.push(z);const w=rec(i+1,v,z);if(w)return w;pre.pop();
  }
 }
 const w=rec(1,C[0][0][1],0n);
 return {low,N,M,calls,w:w&&['0',...w.map(String)]};
}
const none=search(31,2455,9000000), good=search(31,2456,9000000);
if(none.w || none.calls!==2282689 || !good.w || good.calls!==1701068 ||
   good.w.join()!=="0,20369664923735496,29286062738352420,29478589149041158,47762856451602418")throw Error("chart census");
```
