# An unsigned selector for the unbounded physical +2 ladder

December 11, 2026. [Hadamard's unbounded port ladder](https://github.com/eliottcassidy2000/math/commit/84637d6d541ecd89dae1200e882c9ac0e6a28ec1) holds the signed change at exactly +2 while adding arbitrarily many ports of type A or B. Here the **unsigned** lower count has a width-independent read. In the alternating unit-width ladder it has a closed seven-mode expression and hits **every odd residue** to arbitrary dyadic precision, on each parity of the added port count separately. This is modular and prefix coverage, not coverage of every odd integer.

## Four usable gaps and a finite transfer

Use the five fixed vertices {0,1,3,4,8}, the five original ports (9,7,5,2,6) in this order, and precede them by the extra ports in their chain order. Choose one of the 120 singleton orders. Its six gaps include the ends. No port can be immediately before fixed 4 or 8 (they beat every port), or immediately after fixed 3 (every port beats 3), so at most four gaps can carry ports. Reject any forced-empty gap with a forbidden singleton edge.

For each other gap keep three states: empty, occupied with allowed exit to its next singleton, or occupied with forbidden exit. Scan ports in chain order. For a port of width w, choose a nonempty subset J of gaps. If a gap is empty, check its incoming singleton edge; set each selected gap's exit state from the current port's contact. This contributes S(w,|J|), the number of onto assignments of clones to the selected runs. All other gaps remain untouched. At the end reject forbidden exits and check direct singleton arcs for the empty states. Because the ports were in transitive order and each clone run is sorted, this is exact. Each singleton order has at most 3^4=81 states. All width dependence is in powers of 1,2,3,4 from S; deep modulo 2^d only bases 1 and 3 remain, no matter how long the ladder grows.

A useful general consequence is an order-15 annihilator for repeating any fixed nonempty port block with total width W. Work backwards in the basis of functions that are supported at an exact occupied subset Q and are a square-free monomial in a subset J of its exit bits. Within one Q, resetting any marked bit reduces that monomial to a lower degree. The diagonal is therefore Σ_i binom(|Q|−|J|,i)S(w,i)=(|Q|−|J|)^w. When occupancy changes, Q moves to a strict subset going backwards; marks cannot be created. This triangular order works for every contact type. The repeated block has diagonal entries b^W for b=|Q|−|J|∈{0,1,2,3,4}. Along a nontrivial dependency path between two equal diagonals b^W, occupancy must strictly decrease: with unchanged Q a nontrivial step strictly reduces the marks. The same diagonal appears at most 5−b times on such a path (occupancy sizes b,…,4). Expanding the triangular resolvent by paths bounds the pole order by that number. Hence the scalar annihilating polynomial for repetition is ∏_(b=0)^4 (z−b^W)^(5−b), also after summing singleton orders and applying a fixed old suffix.

## Exact unit-alternating heights

Let H_i be the lower count with i extra singleton-width ports starting with A and alternating A,B, with all five original widths one. Write
       
    H_(2k+t) = a + b k + (c + e k) 4^k + (f + g k) 9^k + h 16^k,       t∈{0,1}.

| t | a | b | c | e | f | g | h |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | −385/54 | −22/9 | 478432/3375 | 8768/225 | 18249057/12250 | 21384/175 | 73728/49 |
| 1 | −445/6 | −10 | 331066/375 | 4284/25 | 66378969/12250 | 59928/175 | 240768/49 |

The first 15 values in each parity, replayed below using integer transfer, verify this identity for all k by the annihilator with W=2. The displayed seven modes are minimal (all linear-exponential coefficients are nonzero). For example H_0=3129, H_1=11141, H_2=39295. All boards are strong, and the companion's height is H_i+2.

## Full dyadic read

Modulo 2^d for k≥ceil(d/2), the two pure-even exponential terms 4^k and 16^k vanish, and the residue comes from G(k)=a+bk+(f+gk)9^k. In both parity families v₂(b)=1, v₂(g)=3, and v₂(f)=−1. For a nonzero integer jump m with k,k+m nonnegative, repeated squaring gives v₂(9^(k+m)−9^k)=3+v₂(m). In G(k+m)−G(k), the summand bm therefore uniquely has valuation 1+v₂(m); the other summands are at least 2+v₂(m). Consequently
       
    v₂(G(k+m)−G(k)) = 1+v₂(m).
       
On any full block of 2^(d−1) consecutive k with k≥ceil(d/2), the lower heights run exactly once through all odd residues modulo 2^d; adding 2 permutes the same residues. The (d)-step shortcut Collatz parity bijection gives every finite itinerary that starts odd, in either endpoint considered separately. The two trajectories cannot be programmed independently: the residues remain two apart. No convergence or absolute-target claim follows.

## Independent replay of the finite identity

```js
const paths = (()=>{
const B=[[3,5,6,8,9],[0,4,5,6,8,9],[0,1,3,6],[1,4],[0,2,5,6,7,8,9],[2,3,6],[3],[0,1,2,3,5,6],[2,3,5,6,7,9],[7,5,2,6,3]];
const fixed=[0,1,3,4,8], old=[9,7,5,2,6];
const pm=a=>a.length?a.flatMap((x,i)=>pm(a.filter((_,j)=>j!==i)).map(z=>[x,...z])):[[]];
const orders=pm(fixed);
const choose=(j,b)=>{let x=1n;for(let i=1;i<=b;i++)x=x*BigInt(j-i+1)/BigInt(i);return x;};
function paths(types,widths,flip){
 const P=types.map(t=>t==="A"?[3]:[0,1,3]).concat(old.map(v=>B[v].filter(w=>fixed.includes(w))));
 if(P.length!==widths.length||widths.some(w=>w<1))throw Error("shape");
 const S=widths.map(w=>[0n,...Array.from({length:4},(_,j)=>{let n=0n;for(let b=1;b<=j+1;b++)n+=((j+1-b)%2?-1n:1n)*choose(j+1,b)*BigInt(b)**BigInt(w);return n;})]);
 const A=(a,b)=>a==null||b==null||((a+b===1)?(flip?a===0:a===1):B[a].includes(b));
 let total=0n;
 for(const order of orders){
   const row=[null,...order,null],Q=[];let possible=true;
   for(let i=0;i<6;i++){
     const a=row[i],b=row[i+1];if(a===3||b===4||b===8){if(!A(a,b)){possible=false;break;}}else Q.push([a,b]);
   }
   if(!possible)continue;
   if(Q.length>4)throw Error("too many");
   const p3=Q.map((_,i)=>3**i), N=3**Q.length;
   let D=Array(N).fill(0n);D[0]=1n;
   for(let j=0;j<P.length;j++){
     let X=Array(N).fill(0n);const out=P[j], W=S[j];
     for(let z=0;z<N;z++)if(D[z])for(let mask=1;mask<1<<Q.length;mask++){
       let k=0,y=z,ok=true;for(let i=0;i<Q.length;i++)if(mask>>i&1){
        const [a,b]=Q[i],state=Math.floor(z/p3[i])%3;
        if(!state&&a!=null&&out.includes(a)){ok=false;break;}
        y+=((b==null||out.includes(b)?1:2)-state)*p3[i];k++;
       }
       if(ok)X[y]+=D[z]*W[k];
     }
     D=X;
   }
   for(let z=0;z<N;z++)if(D[z]&&Q.every(([a,b],i)=>{const q=Math.floor(z/p3[i])%3;return q===1||q===0&&A(a,b);})){total+=D[z];}
 }
 return total;
}
return paths;
})();
const coeff = [[["-385","54"],["-22","9"],["478432","3375"],["8768","225"],["18249057","12250"],["21384","175"],["73728","49"]],[["-445","6"],["-10","1"],["331066","375"],["4284","25"],["66378969","12250"],["59928","175"],["240768","49"]]];
for(let t=0;t<2;t++)for(let k=0;k<15;k++){
 const types=Array.from({length:2*k+t},(_,j)=>j%2?"B":"A");
 const w=Array(types.length+5).fill(1);
 const factors=[1n,BigInt(k),4n**BigInt(k),BigInt(k)*4n**BigInt(k),9n**BigInt(k),BigInt(k)*9n**BigInt(k),16n**BigInt(k)];
 const denom=coeff[t].reduce((d,[,b])=>d*BigInt(b),1n);
 const num=coeff[t].reduce((x,[a,b],i)=>x+BigInt(a)*(denom/BigInt(b))*factors[i],0n);
 const H=paths(types,w,0);
 if(num!==denom*H||paths(types,w,1)!==H+2n)throw Error([t,k]);
}
```
