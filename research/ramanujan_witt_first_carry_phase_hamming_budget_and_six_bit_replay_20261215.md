# General binary carry phases: exact fixed one-lie price, and a six-input adaptive coincidence

The [four-arc noisy Witt carry](https://github.com/eliottcassidy2000/translations/commit/9e5b12fd05de016e8c07dce9d81e52909b84c909) has different even and odd phases under one lie. For m binary inputs write p(x)=Σx_i and Q(x)=Σ_(i<j)x_i x_j, the first carry. For a reliable supplied low bit p(x)=s, the number d of effective directions is
```
m odd:   d=m−1, either phase;
m even:  d=m−2 when s=m/2 mod 2, and d=m−1 otherwise.
```
Without the low bit, d=m−1 if m≡1 mod 4, and d=m otherwise (including m even). This count says exactly how many independent fixed linear probes are needed cleanly. Its robust extension, allowing separately faultable repeats, is d+r reads against one lie, where r is the smallest integer with d+r≤2^r−1, for d>=1. The constant d=0 requires nothing.

**Periods.** Polarizing gives B(x,y)=p(x)p(y)+x·y. On the fixed phase the direction space is the even hyperplane, on which the dot product has radical span(1,…,1) exactly when m is even, and trivial radical when m is odd. In the former case Q changes under that radical shift by m/2+s mod 2. Without conditioning, the radical of B is trivial when m is even and span(1,…,1) when m is odd; Q changes there by (m−1)/2 mod 2. Thus for every direction outside the resulting period space there is an input pair with that difference and different outputs.

**Fixed noisy price.** Restrict any proposed read bank to a transversal of the period space. The images form a binary linear code of dimension d and minimum distance at least three: a nonzero transversal difference can change the output and any pair within distance two can give the same once-corrupted answers. Disjoint radius-one balls imply 2^d(1+N)≤2^N for N reads. Conversely choose an r-by-(d+r) parity-check matrix whose columns are distinct nonzero vectors including the r basis columns. Its kernel has dimension d and distance at least three. Encode coordinates on the quotient by this code; its coordinates are the chosen XOR probes. This proves the exact fixed price.

**Six inputs.** With m=6, odd supplied parity has d=4 and price 7, even supplied parity has d=5 and price 9. These prices can be attained without repeating a probe: for d=4 use systematic [7,4,3] Hamming probes, and for d=5 take the five distinct weight-two syndrome columns of K_4 with one edge removed and the four unit columns. The four resulting parity probes are distinct and each uses at least two data bits. Yet both phases have **exact adaptive cost six** with one lie. The normal forms on their active data are x₁x₂+x₃x₄ and x₁x₂+x₃x₄+z. The minimax replay below rejects five even if repetitions are permitted and finds six without repetitions. For the inactive phase, keeping its extra unused input cannot beat the lower bound after restricting it to a fixed value.

This six-input example can describe a local binary carry bank; it is not a fixed-model claim for the full tournament report or an arithmetic gluing statement.

```js
function test(n,active,h){
let code=Array.from({length:1<<n},(_,x)=>Array.from({length:n>>1},(_,j)=>((x>>(2*j))&(x>>(2*j+1))&1)).reduce((a,b)=>a^b,+(active&&((x>>(n-1))&1))));
const parity=x=>{let v=0;while(x){v^=1;x&=x-1}return v};
let Y=code.reduce((m,v,i)=>m|(v<<i),0), C=Array.from({length:(1<<n)-1},(_,j)=>code.reduce((m,_,i)=>m|(parity(i&(j+1))<<i),0));
let M=new Map(),calls=0;
function f(Q,A,B,h){
 calls++;const U=A|B;if(!(U&Y)||!(U&~Y))return true;if(!h)return false;
 const key=[Q,A,B,h].join(",");if(M.has(key))return M.get(key);
 let ans=false;
 for(let q=Q;q;q&=q-1){let b=q&-q,j=31-Math.clz32(b),P=C[j],N=~P;
 if(f(Q^b,A&N,(B&N)|(A&P),h-1)&&f(Q^b,A&P,(B&P)|(A&N),h-1)){ans=true;break;}
 }
 M.set(key,ans);return ans;
}
return [f((2**C.length-1)|0,((2**code.length-1)|0),0,h),calls,M.size];
}

const noRepeat=test;
const repeat=(()=>{function testR(n,active,h){
let code=Array.from({length:1<<n},(_,x)=>Array.from({length:n>>1},(_,j)=>((x>>(2*j))&(x>>(2*j+1))&1)).reduce((a,b)=>a^b,+(active&&((x>>(n-1))&1))));
const parity=x=>{let v=0;while(x){v^=1;x&=x-1}return v};
let Y=code.reduce((m,v,i)=>m|(v<<i),0), C=Array.from({length:(1<<n)-1},(_,j)=>code.reduce((m,_,i)=>m|(parity(i&(j+1))<<i),0));
let M=new Map(),calls=0;
function f(Q,A,B,h){
 calls++;const U=A|B;if(!(U&Y)||!(U&~Y))return true;if(!h)return false;
 const key=[Q,A,B,h].join(",");if(M.has(key))return M.get(key);
 let ans=false;
 for(let q=Q;q;q&=q-1){let b=q&-q,j=31-Math.clz32(b),P=C[j],N=~P;
 if(f(Q,A&N,(B&N)|(A&P),h-1)&&f(Q,A&P,(B&P)|(A&N),h-1)){ans=true;break;}
 }
 M.set(key,ans);return ans;
}
return [f((2**C.length-1)|0,((2**code.length-1)|0),0,h),calls,M.size];
}
return testR;})();
for(const [n,active] of [[4,false],[5,true]]){
 if(repeat(n,active,5)[0]||!noRepeat(n,active,6)[0])throw Error("unexpected budget");
}
console.log("both reliable phases take six");
```
