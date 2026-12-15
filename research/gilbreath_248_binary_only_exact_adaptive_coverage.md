# Binary only: four adaptive replies cover 567; four fixed cover 441

Extending the [binary and ternary coverage census](https://github.com/eliottcassidy2000/math/blob/f129f101386003c0f8a62ed10bfc0a704494699e/research/gilbreath_mixed_guard_binary_ternary_safe_coverage.md), the exact fixed coverage at budgets 0 through 5 is 0,0,0,294,441,630; adaptive coverage is 0,0,0,294,567,630. No bank accepts the actual reference at budgets ≤2; all stated nonzero optima can accept it. Counts refer to projected tuples only.

In the full parity quotient a fiber is contaminated iff f=1, a=b=1, or d odd and e even. The deep c disappears because c=5,6 supply both parities. Both parities of c occur over every five-active-bit input and have the same contamination and a constant weight ratio 4:3. Freeze c separately to bound an adaptive tree by the same five-bit optimum in both slices; ignore c to attain the bound. The five-bit weights are 21×(4 or 3) according as e is even or odd, summing over c.

For four adaptive reads, reject f=1. If d is even, read a,b and accept unless both are one (441). If d is odd, read e,a and accept e odd and a=0 (126). The reference is accepted. To reach full binary coverage, degree five of the acceptance polynomial over F₂ gives an independent adaptive lower bound: each accepting leaf is a product of ≤k affine predicates, so a depth-k parity tree has degree ≤k.

Exact replay: enumerate affine-fibre splits for adaptive reads and the 374 row subspaces for fixed reads. The forced flag tracks the zero reply branch containing the reference.
```js
const data=(()=>{
const P=x=>{x^=x>>4;x^=x>>2;x^=x>>1;return x&1};
const W=Array.from({length:32},(_,i)=>{const [a,b,d,e,f]=Array.from({length:5},(_,k)=>(i>>k)&1);return f||a*b||d*(1-e)?0:21*(e?3:4)});
const full=(1n<<32n)-1n;
const M=Array.from({length:31},(_,i)=>W.reduce((n,_,x)=>P(x&(i+1))?n|(1n<<BigInt(x)):n,0n));
const allBad=W.reduce((n,w,x)=>w?n:n|(1n<<BigInt(x)),0n);
const sum=n=>W.reduce((m,w,i)=> (n>>BigInt(i))&1n?m+w:m,0);
const memo=Array.from({length:6},()=>new Map);
function opt(n,k,force){if(!(n&allBad))return sum(n);if(!k)return force?-Infinity:0;
 const C=memo[k],id=n*2n+BigInt(force);
 if(C.has(id))return C.get(id);
 let y=force?-Infinity:0;
 for(const v of M){const a=n&(full^v),b=n&v;if(!a||!b)continue;y=Math.max(y,opt(a,k-1,force)+opt(b,k-1,false))}
 C.set(id,y);return y;
}
let B=[[0]],seen=new Set(["0"]),fixed=Array(6).fill(-Infinity),freeFixed=Array(6).fill(0);
for(const v of B){const d=Math.log2(v.length);let hit=full;for(const x of v)if(x)hit&=full^M[x-1];let used=0n,tot=0;
for(let i=0;i<32;i++){const bit=1n<<BigInt(i);if(used&bit)continue;let h=0n;for(let j=0;j<32;j++)if((hit>>BigInt(j))&1n)h|=1n<<BigInt(i^j);used|=h;if(!(h&allBad))tot+=sum(h)}
if(!(hit&allBad))fixed[d]=Math.max(fixed[d],tot);freeFixed[d]=Math.max(freeFixed[d],tot);
for(let x=1;x<32;x++)if(!v.includes(x)){const z=v.concat(v.map(y=>x^y)).sort((a,b)=>a-b),s=z.join();if(!seen.has(s)){seen.add(s);B.push(z)}}
}
return {fixed,freeFixed,adaptive:memo.map((_,i)=>opt(full,i,true)),freeAdaptive:memo.map((_,i)=>opt(full,i,false)),subspaces:B.length}
})();
if(data.freeFixed.join()!=="0,0,0,294,441,630"||data.freeAdaptive.join()!=="0,0,0,294,567,630"||data.fixed.slice(3).join()!=="294,441,630"||data.adaptive.slice(3).join()!=="294,567,630")throw Error("frontier");
console.log(data);
```
