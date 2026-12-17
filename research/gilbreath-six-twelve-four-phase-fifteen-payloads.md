# Four phases in the 6/12 alphabet: exactly one payload is impossible

This goes one level beyond the [binary two-phase solver](https://github.com/eliottcassidy2000/math/blob/8ff71dd707b72a385686785f4ac765c2a442454e/research/gilbreath-six-twelve-two-phase-lift-exact-prime-wheel.md) and [its unrestricted input census](https://github.com/eliottcassidy2000/math/blob/80faeb9fa07bf2e8dbdf740c114e13858506e8e6/research/gilbreath-six-twelve-two-phase-no-input-exception-cap.md). A payload is one of the four bits in the depth-eight row of a 12-site tape: one depth-two value from each of four three-site source tapes, in output residue order modulo four. All words use gaps 6 or 12 and need not be strict. Admissibility refers to the endpoint wheel, not actual primality or consecutivity.

**Exact result.** Fifteen of the sixteen named four-bit payloads occur. Only 1111 fails. There are 68 admissible output words; every one factors through two admissible intermediate six-site words (129 choices of output and ordered intermediate pair). Least spans are 90, 96 or 102, depending on the payload. For example 1101 has span 90 and is attained by gap mask 564, low bit first. The all-zero payload is possible but requires span 102.

## The simple obstruction

Mark the long gaps by e, a word of 11 bits. At depth eight the normalized row is Δ^7 e over F₂, with Δ=1+E. All eight coefficients of Δ^7 are one, so demanding 1111 says the first eight bits have odd parity and e_(i+8)=e_i for i=0,1,2. Only 128 seeds remain. Exactly eight pass the normalized endpoint wheel modulo 5; every one of those covers all seven residues mod 7. No higher prime is needed to exclude 1111.

A positive output word factors through admissible intermediate words exactly when the two parity subsequences of Δ³e are first differences of admissible five-gap bit words. For any chosen intermediate, its Δ³ output selects the two three-site leaf bits; these always have admissible leaf words. The interleaving orders agree because applying one more stride-two block of differences uses Δ⁴ on the output, giving Δ⁷. All endpoint wheels are exact: for at most 12 endpoints primes larger than 12 cannot be covered, and 2 and 3 are automatically avoided by the original 6/12 offsets. Including 13 in the replay is redundant.

## Replay

```js
const calc=()=>{
const P=[5,7,11,13], diff=a=>a.slice(1).map((v,i)=>v^a[i]), dx=(a,k)=>{for(let j=0;j<k;j++)a=diff(a);return a;}, bits=(m,k)=>Array.from({length:k},(_,i)=>m>>i&1), allowed=e=>{const sites=[0];for(const x of e)sites.push(sites.at(-1)+1+x);return P.every(p=>new Set(sites.map(v=>v%p)).size<p);};
const rec={}, sect=(a,b)=>a.filter((_,i)=>(i%2)===b);
for(let m=0;m<32;m++){const e=bits(m,5);if(allowed(e))(rec[diff(e).join("")]??=[]).push(m);}
const direct={}, nested={};let tails=0,trips=0,total=0;const upd=(m,span,k,obj)=>{(obj[k]??=[]).push([span,m]);};
for(let m=0;m<2048;m++){
const e=bits(m,11);if(!allowed(e))continue;
const z=dx(e,7).join(""),sp=6*(11+e.reduce((a,b)=>a+b,0));
upd(m,sp,z,direct);total++;
const r=dx(e,3), U=rec[sect(r,0).join("")],V=rec[sect(r,1).join("")];
if(U&&V){tails++;trips+=U.length*V.length;upd(m,sp,z,nested);}
}
const s=o=>Object.entries(o).sort((a,b)=>a[0].localeCompare(b[0])).map(([k,a])=>[k,a.length,a.reduce((v,w)=>v[0]<=w[0]?v:w)]);
return {total,tails,trips,direct:s(direct),nested:s(nested)};
};
const a=calc();
if(a.total!==68||a.tails!==68||a.trips!==129||a.direct.length!==15||
   a.direct.some(([k])=>k==="1111"))throw Error("four-phase census");
let n5=0,n7=0;
for(let m=0;m<256;m++){
 const w=Array.from({length:8},(_,i)=>m>>i&1);
 if(w.reduce((x,y)=>x^y,0)!==1)continue;
 const A=[0]; for(const x of w.concat(w.slice(0,3)))A.push(A.at(-1)+1+x);
 if(new Set(A.map(x=>x%5)).size===5)continue;
 n5++;
 if(new Set(A.map(x=>x%7)).size<7)n7++;
}
if(n5!==8||n7)throw Error("all-ones obstruction");
console.log(a);
```
