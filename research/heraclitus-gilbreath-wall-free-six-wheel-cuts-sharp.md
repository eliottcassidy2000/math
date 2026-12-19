# Gilbreath without measured wall colors: six early wheel cuts are sharp

December 19, 2026. **Six** cuts from the first nine are necessary and sufficient on this finite panel, and **15** six-cut banks work. Example: `{1,2,3,4,5,8}`. Each cut applies the ordinary `{3,5,7}` wheel, with the exception for an endpoint equal to the testing prime. In particular, this is a count of cuts, not of individual divisibility predicates.

This changes one input of the [previous four-cut certificate](https://github.com/eliottcassidy2000/math/blob/a6ee11129350d87c6a76a3c896ea71471caea906/research/heraclitus-gilbreath-four-small-prime-screens-no-exact-reads.md): **discard every positive-depth measurement on the wall itself**. Keep the cap 36, positivity, the starting mark 3, all measured source residues modulo 8, and the measured off-wall residues modulo 8 through depth 64. This is not a reduction in the number of off-wall colors, and it uses none of the individually measured source upper bounds or exact half-gaps. It complements the [separate cone budget with wall and reset distinguished](https://github.com/eliottcassidy2000/math/blob/673fb0e033bc3abae1135cb2644cdd0538770d4d/research/euler-gilbreath-sparse-cones-wall-versus-reset.md) and its [27-exception whole-wall continuation](https://github.com/eliottcassidy2000/math/blob/8e1caf0cc429f069b911c2134643feba2cad4575/research/gilbreath-wall-only-27-exceptions-sharp.md), which use different measured inputs. The optimization here is over subsets of cuts 1–9 under the fixed wheel and fixed color bank. It does not exclude a more efficient certificate allowing later cuts, a larger wheel, or information about consecutiveness.

## Two separate checks

Let `a_j` be the 8,192 actual prime half-gaps from starting prime 3 to ending prime 84,053. For any consistent positive capped tape `u`, put `d^0_i=u_i`, `d^(r+1)_i=|d^r_(i+1)-d^r_i|` and `p_n=3+2 sum_{i<n}u_i`. The wall test is `d^r_0 <= 1`: in the original prime-difference triangle the leading value starts at 1 and its successive updates are `|1-2d^r_0|` as long as it stays at 1.

After `n` appends, retain the right diagonal `(d^j_(n-1-j))_(0<=j<=min(n-1,64))`. Appending a symbol puts that symbol in slot zero and recursively takes the difference between the new previous slot and the old previous slot. All positive-depth slots except `n=j+1` must match the measured color: that equation picks out the omitted wall. Merge states only with identical retained diagonals and arithmetic phase. Up to the last wheel cut, retain `p_n` exactly for `p_n<=7` and residue modulo 105 otherwise; after the last cut forget it. For the early test also carry a bit which marks an earlier failed wall test, so merging cannot erase a historical failure.

1. **Early wall:** At prefix 65, no bad-flag state remains for any of the 15 named banks. The example bank peaks at 808 states. No positive-depth wall color was compared.
2. **Full binary reset:** Ignore all wheel tests and historical flags in a separate scan. Each off-wall value at depth 64 is at most 1 (8,556 peak states, exact maximum 1). The wall slot at depth 64 was already settled by the early test. From that entire binary row onward absolute difference is XOR, so the remaining original prime-difference heads stay 1 on the finite panel.

## Sharpness on the *full* color panel

The lower bound does not merely come from a bad prefix that could be killed by later colors. There are 19 explicit replacement prefixes in the verifier. Each matches all given colors, violates the wall before prefix 65, and has exactly the true truncated right diagonal at prefix 66. Splicing the unmodified source suffix therefore preserves every subsequent supplied color by the diagonal recurrence. Reconstructed marks need not rejoin the true primes, but no divisibility test is requested after cut 9. The witnesses collectively cover all 126 five-cut banks and the other 69 six-cut banks; small banks extend to a five-cut bank and inherit its witness. One of the splices violates just cut 8, explaining why every successful bank must include it. The nine-cut menu from the earlier model is not assumed to be globally optimal.

This is a finite input/reconstruction certificate, not a proof of Gilbreath's conjecture or a claim that the adversarial tapes are consecutive primes. A next test is to replace the supplied off-wall residues beyond row 15 by the exact shared cones of the separate sparse-cone lane, without reintroducing wall reads.

## Standalone replay (standard JavaScript)

```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=64, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);
function scan(K,bank,track) {
 let data=[], live=[{d:[],prime:3,bad:false}], max=1, row64=0;
 const last=bank.at(-1)??0, check=new Set(bank);
 for(let n=1;n<=K;n++){
   data=step(data,actual[n-1]); const next=new Map();
   for(const {d,prime,bad} of live) for(let u=data[0]%8||8;u<=36;u+=8) {
     const p=prime+2*u;
     if(check.has(n)&&rejects(p)) continue;
     const f=step(d,u);
     if(f.some((x,j)=>j!==0&&n!==j+1&&((x-data[j])%8!==0))) continue;
     const danger=track&&(bad||(n<=D+1&&f.at(-1)>1));
     if(n>D+1) row64=Math.max(row64,f[D]);
     const phase=n>=last?0:p<=7?p:7+p%105+1;
     const key=String.fromCharCode(...f)+"|"+phase+"|"+Number(danger);
     if(!next.has(key)) next.set(key,{d:f,prime:n>=last?0:p,bad:danger});
   }
   live=[...next.values()]; if(!live.length) throw Error("lost measured tape");
   max=Math.max(max,live.length);
 }
 return {bad:live.filter(s=>s.bad).length,max,row64};
}
const expected=[[1,2,3,4,5,8],[2,3,4,5,6,8],[1,2,4,5,7,8],[1,3,4,5,7,8],[2,4,5,6,7,8],[3,4,5,6,7,8],[1,2,3,5,8,9],[2,3,5,6,8,9],[1,3,4,7,8,9],[1,3,5,7,8,9],[1,4,5,7,8,9],[3,4,6,7,8,9],[2,5,6,7,8,9],[3,5,6,7,8,9],[4,5,6,7,8,9]];
const certificates=[{"edits":[[2,18],[3,9],[4,26],[6,18],[7,27],[8,9],[9,19],[10,18],[11,9],[12,10],[13,19],[14,19],[15,9],[16,27],[17,18],[19,27],[20,10],[21,19],[22,20],[23,10],[24,9],[25,18],[27,10],[28,15],[30,11],[32,13],[34,11],[35,19],[36,10],[37,19],[38,11],[40,13],[42,10]],"miss":[6,8]},{"edits":[[2,18],[3,9],[4,10],[6,18],[7,27],[8,9],[9,19],[10,18],[11,9],[12,10],[13,19],[14,19],[15,9],[16,27],[17,18],[19,27],[20,10],[21,19],[22,20],[23,10],[24,9],[25,18],[27,10],[28,15],[30,11],[32,13],[34,11],[35,19],[36,10],[37,19],[38,11],[40,13],[42,10]],"miss":[5,7]},{"edits":[[1,9],[2,18],[4,26],[5,9],[6,18],[7,19],[8,9],[9,27],[10,18],[12,10],[13,27],[14,19],[16,11],[17,10],[19,19],[20,10],[21,27],[22,36],[23,18],[24,9],[25,10]],"miss":[8]},{"edits":[[2,26],[3,9],[4,18],[6,10],[7,11],[9,19],[10,10],[11,9],[12,18],[13,35],[14,27],[15,9],[16,19],[17,18],[18,9],[19,27],[20,18],[21,19],[22,28],[23,10],[25,18],[26,9],[27,10],[28,15],[30,11],[32,13],[34,11],[35,19],[36,10],[37,19],[38,11],[40,13],[42,10]],"miss":[4,6,7,9]},{"edits":[[0,25],[1,9],[2,26],[3,17],[4,18],[5,9],[6,10],[7,19],[9,11],[10,10],[13,11],[14,11],[16,19],[17,10],[18,9],[19,19],[20,18],[21,27],[22,28],[23,18],[24,17],[25,26],[26,9],[27,18],[28,23],[29,10],[30,19],[31,9],[32,21],[33,9],[34,19],[35,11],[37,11],[38,19],[39,9],[40,21],[41,9],[42,18],[43,9],[44,14],[45,14],[46,10],[47,9],[48,10],[49,11],[50,9]],"miss":[3,7]},{"edits":[[0,17],[1,25],[2,26],[3,17],[4,18],[5,9],[6,26],[7,35],[8,17],[9,27],[10,26],[11,17],[12,18],[13,27],[14,27],[15,17],[16,35],[17,26],[18,9],[19,35],[20,18],[21,27],[22,28],[23,18],[24,17],[25,26],[26,9],[27,18],[28,23],[29,10],[30,19],[31,9],[32,21],[33,9],[34,19],[35,11],[37,11],[38,19],[39,9],[40,21],[41,9],[42,18],[43,9],[44,14],[45,14],[46,10],[47,9],[48,10],[49,11],[50,9]],"miss":[2,7]},{"edits":[[0,9],[2,10],[3,9],[4,18],[6,10],[7,27],[9,19],[10,10],[11,9],[12,18],[13,35],[14,27],[15,9],[16,19],[17,18],[18,9],[19,27],[20,18],[21,19],[22,28],[23,10],[25,18],[26,9],[27,10],[28,15],[30,11],[32,13],[34,11],[35,19],[36,10],[37,19],[38,11],[40,13],[42,10]],"miss":[1,6,7,9]},{"edits":[[1,9],[2,18],[3,9],[4,18],[5,9],[6,18],[7,27],[8,17],[9,27],[10,18],[11,9],[12,18],[13,27],[14,19],[15,9],[16,19],[17,10],[19,11],[21,11],[22,20],[23,10],[25,10],[27,10],[28,15],[30,11],[32,13],[34,11],[35,19],[36,10],[37,19],[38,11],[40,13],[42,10]],"miss":[4,9]},{"edits":[[2,10],[4,10],[6,10],[7,19],[8,9],[9,19],[10,10],[12,10],[13,19],[14,27],[15,17],[16,27],[17,18],[18,9],[19,19],[20,10],[21,19],[22,28],[23,18],[24,9],[25,18],[26,9],[27,18],[28,23],[29,10],[30,19],[31,9],[32,21],[33,9],[34,19],[35,11],[37,11],[38,19],[39,9],[40,21],[41,9],[42,18],[43,9],[44,14],[45,14],[46,10],[47,9],[48,10],[49,11],[50,9]],"miss":[3,5,6]},{"edits":[[1,17],[2,34],[4,26],[6,18],[7,35],[8,9],[9,35],[10,18],[12,10],[13,19],[14,19],[16,27],[17,18],[18,17],[19,35],[20,26],[21,35],[22,36],[23,18],[24,9],[25,18],[28,15],[29,10],[30,11],[31,9]],"miss":[2,5,9]},{"edits":[[0,9],[2,18],[4,26],[6,18],[7,35],[8,9],[9,35],[10,18],[12,10],[13,19],[14,19],[16,27],[17,18],[18,17],[19,35],[20,26],[21,35],[22,36],[23,18],[24,9],[25,18],[28,15],[29,10],[30,11],[31,9]],"miss":[1,6]},{"edits":[[0,25],[2,34],[3,17],[4,26],[6,18],[7,35],[8,9],[9,35],[10,18],[12,10],[13,19],[14,19],[16,27],[17,18],[18,17],[19,35],[20,26],[21,35],[22,36],[23,18],[24,9],[25,18],[28,15],[29,10],[30,11],[31,9]],"miss":[2,3,9]},{"edits":[[2,34],[3,17],[4,26],[6,18],[7,35],[8,9],[9,35],[10,18],[12,10],[13,19],[14,19],[16,27],[17,18],[18,17],[19,35],[20,26],[21,35],[22,36],[23,18],[24,9],[25,18],[28,15],[29,10],[30,11],[31,9]],"miss":[3,5,9]},{"edits":[[2,18],[4,10],[6,18],[7,35],[8,9],[9,35],[10,18],[12,10],[13,19],[14,19],[16,27],[17,18],[18,17],[19,35],[20,26],[21,35],[22,36],[23,18],[24,9],[25,18],[28,15],[29,10],[30,11],[31,9]],"miss":[4,5]},{"edits":[[0,17],[1,9],[2,10],[3,9],[4,10],[5,9],[6,10],[7,11],[8,9],[9,11],[10,10],[11,9],[12,10],[13,11],[14,11],[15,9],[16,11],[17,10],[18,9],[19,11],[20,10],[21,11],[22,12],[23,10],[24,9],[25,10],[26,9],[27,10],[28,15],[30,11],[32,13],[34,11],[35,19],[36,10],[37,19],[38,11],[40,13],[42,10]],"miss":[2,3,4]},{"edits":[[0,9],[2,34],[3,9],[4,26],[6,18],[7,27],[8,9],[9,19],[10,18],[11,9],[12,10],[13,19],[14,19],[15,9],[16,27],[17,18],[19,27],[20,10],[21,19],[22,20],[23,10],[24,9],[25,18],[27,10],[28,15],[30,11],[32,13],[34,11],[35,19],[36,10],[37,19],[38,11],[40,13],[42,10]],"miss":[1,3,5]},{"edits":[[0,17],[1,17],[2,18],[4,26],[6,18],[7,35],[8,9],[9,35],[10,18],[12,10],[13,19],[14,19],[16,27],[17,18],[18,17],[19,35],[20,26],[21,35],[22,36],[23,18],[24,9],[25,18],[28,15],[29,10],[30,11],[31,9]],"miss":[5,9]},{"edits":[[0,25],[1,25],[2,34],[3,17],[4,26],[5,9],[6,18],[7,19],[8,9],[9,27],[10,18],[12,10],[13,27],[14,19],[16,11],[17,10],[19,19],[20,10],[21,27],[22,36],[23,18],[24,9],[25,10]],"miss":[3,4,6]},{"edits":[[0,25],[2,18],[3,9],[4,10],[6,18],[7,27],[8,9],[9,19],[10,18],[11,9],[12,10],[13,19],[14,19],[15,9],[16,27],[17,18],[19,27],[20,10],[21,19],[22,20],[23,10],[24,9],[25,18],[27,10],[28,15],[30,11],[32,13],[34,11],[35,19],[36,10],[37,19],[38,11],[40,13],[42,10]],"miss":[2,3,5]}];
function checkSplice({edits,miss}) {
 const tape=actual.slice(0,66);
 for(const [i,u] of edits) tape[i]=u;
 let d=[],a=[],p=3,flag=false;
 const hits=[];
 for(let n=1;n<=66;n++){
   const u=tape[n-1];if(u<1||u>36)throw Error("bad bound");
   p+=2*u;if(n<=9&&rejects(p))hits.push(n);
   d=step(d,u);a=step(a,actual[n-1]);
   if(d.some((x,j)=>(j===0||n!==j+1)&&(x-a[j])%8!==0))throw Error("bad color");
   if(n<=65&&d.at(-1)>1)flag=true;
 }
 if(!flag||!d.every((u,j)=>u===a[j])||hits.join()!==miss.join())throw Error("invalid splice");
 return new Set(hits);
}
function verify(){
 const global=scan(N,[],false);
 if(global.row64!==1)throw Error("row-64 reset failed");
 const misses=certificates.map(checkSplice);
 let k5=0,k6bad=0;
 for(const b of subsets(5)){if(!misses.some(m=>b.every(i=>!m.has(i))))throw Error("uncovered bank");k5++;}
 for(const b of subsets(6)){
   const good=expected.some(s=>s.join()===b.join());
   const witness=misses.some(m=>b.every(i=>!m.has(i)));
   if(good===witness)throw Error("unclassified six-set");
   if(good&&scan(65,b,true).bad)throw Error("bad sufficient bank");
   if(witness)k6bad++;
 }
 return {global,k5,k6bad,k6good:expected.length,spliceCount:misses.length,example:scan(65,expected[0],true)};
}

console.log(verify());
```
