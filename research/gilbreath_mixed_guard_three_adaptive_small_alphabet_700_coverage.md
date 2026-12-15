# Three adaptive small-alphabet probes certify 700 guard tuples

This continues the [392-tuple two-probe result](https://github.com/eliottcassidy2000/math/blob/f129f101386003c0f8a62ed10bfc0a704494699e/research/gilbreath_mixed_guard_binary_ternary_safe_coverage.md). Use the exact [projected guard predicate](https://github.com/eliottcassidy2000/math/blob/1873f69c5caa051e655df9441b4889a87593c428/research/nemenyi_gilbreath_mod6_guard_combined_coverage_crt_frontier.md) on the six deficits (a,b,c,d,e,z) at offsets (+16,+17,+40,+41,+42,+98). The nuisance variables are suppressed. A tuple has at least one failing completion precisely when
```
z=1 OR a=b=1 OR (c in {5,6}, d=5, e=6).
```

A three-query tree using only moduli 2 and 3 certifies **700 of the 2,352 projected tuples**, including the actual reference. This is the **exact optimum conditional on beginning with d mod 3**; for arbitrary first probes it is a lower bound on achievable coverage, not a global optimum.

* Query d mod 3 first. If the answer is 0 or 1, the deep failure is impossible. Query a mod 2. If a=0, query z mod 2 and accept iff z=0; if a=1, query b+z mod 3 and accept iff the sum is zero. These branches certify all three good outside patterns for each of the four d-values in question, giving 3 × 4 × 7 × 7 = **588** tuples.
* If d mod 3 is 2, read e mod 3 next. Reject if it is zero. Otherwise read a+z mod 3 and accept iff it is zero. This requires a=z=0 (with b free), and e=6 has been excluded. The remaining contribution is 2 × 2 × 7 × 4 = **112**.

The extra information from moving the second probe by branch is real: in the two low-risk branches the remaining budget tests all outside marks, while in the high-risk branch one probe is reserved for the inner triple. Any residue-linear probe on these six coordinates may be implemented by putting nuisance weights at multiples of the modulus.

## Exact conditional search

The first two low-risk branches cannot certify more than their 294 safe tuples each. For the d=2 residue branch, exhaust all possible second probes, then choose the best third probe separately for each second answer. There are 63 nonzero binary directions and 364 nonzero ternary directions; multiplying a form by a unit simply relabels replies. After reducing the tuple coordinates mod 6, retain the number of lifts of each address and a boolean marking whether any lift can fail. A leaf is safe iff it contains no flagged address. The maximum for the d=2 branch is 112. The same replay checks that first probing a+z mod 3 or d+e mod 3 also has conditional optimum 700. It does not give an upper bound pooled over all 427 possible first forms.

All certification counts are finite and weighted by distinct original projected tuples, not by frequencies of prime-derived configurations.

```js
function verify() {

const rows=[];for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<6;c++)for(let d=0;d<6;d++)for(let e=0;e<6;e++)for(let z=0;z<2;z++)rows.push({v:[a,b,c,d,e,z],n:(c===0?2:1)*(e===0?2:1),bad:z||a*b||(d===5&&e===0&&(c===0||c===5))});
const N=rows.length,good=Uint8Array.from(rows.map(w=>w.bad?0:w.n)),bad=Uint8Array.from(rows.map(w=>+!!w.bad));
const qs=[];for(let q of [2,3])for(let k=1;k<q**6;k++){let t=k,w=Array.from({length:6},()=>{let x=t%q;t=(t-x)/q;return x;});if(w.find(Boolean)!==1)continue;const rep=rows.map(({v})=>w.reduce((s,x,i)=>s+x*v[i],0)%q);qs.push({q,w,rep:Uint8Array.from(rep),m2:Uint8Array.from(rep.map(x=>1<<x))});}
function get(q,w){return qs.findIndex(x=>q===x.q&&x.w.join()===w.join());}
const e=(i)=>Array.from({length:6},(_,j)=>+(i===j));const s=(a,b)=>a.map((x,i)=>x+b[i]);
const firsts=[...Array.from({length:6},(_,i)=>get(2,e(i))),...Array.from({length:6},(_,i)=>get(3,e(i))),get(3,s(e(0),e(1))),get(3,s(e(0),e(5))),get(2,s(e(0),e(1))),get(2,s(e(2),e(4))),get(3,s(e(2),e(4))),get(3,s(e(3),e(4))),get(2,s(e(3),e(4)))];
function split(I,h){const g=qs[h],v=Array.from({length:g.q},()=>[]);for(const i of I)v[g.rep[i]].push(i);return v;}
function bestLast(I,ref){let M=-1,J=-1,S=-1;const G=I.filter(i=>good[i]),B=I.filter(i=>bad[i]);if(!B.length)return {M:G.reduce((s,i)=>s+good[i],0),J:-1,S:0};if(!G.length)return {M:0,J:-1,S:7};for(let j=0;j<qs.length;j++){
 const q=qs[j],D=q.m2;let mask=0;for(let k=0;k<B.length;k++){mask|=D[B[k]];if(mask===(1<<q.q)-1||(ref&&(mask&1)))break;}
 if((ref&&(mask&1))||mask===(1<<q.q)-1)continue;
 let sum=0;for(let k=0;k<G.length;k++){const i=G[k];if(!(mask&D[i]))sum+=good[i];}
 if(sum>M){M=sum;J=j;S=mask;}
}return {M,J,S};}
const show=(j)=>j<0?null:[qs[j].q,qs[j].w];
function work(h){let res=[];for(const [b,I] of split(rows.map((_,i)=>i),h).entries()){
 let ans={val:-1};for(let k=0;k<qs.length;k++){
 const hs=split(I,k).map((Z,c)=>bestLast(Z,!b&&!c));
 if(hs.some(z=>z.M<0))continue;let val=hs.reduce((s,z)=>s+z.M,0);if(val>ans.val)ans={val,k:show(k),hs:hs.map(z=>[show(z.J),z.S,z.M])};
 }
 res.push(ans);
}return {first:show(h),score:res.reduce((s,x)=>s+x.val,0),res};}

const w=work(get(3,e(3))), x=work(get(3,s(e(0),e(5)))), y=work(get(3,s(e(3),e(4))));
if(w.score!==700||w.res.map(z=>z.val).join()!=="294,294,112"||x.score!==700||y.score!==700)throw Error([w,x,y]);
return {w,x,y};
}
console.log(verify());
```
