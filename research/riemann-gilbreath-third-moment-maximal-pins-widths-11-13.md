# Third-moment prime aliases with six, seven and eight initial primes pinned

The [arbitrary-prefix parity test](https://github.com/eliottcassidy2000/math/blob/f4167d64837aab6247368e3f389527ddcbae207e/research/gilbreath-pascal-parity-arbitrary-prefix-pins.md) predicts a width jump from ten to eleven at six pinned initial primes. The jump is attained by an all-prime pair, and the next two pinned-prefix lengths are attained at their rank lower bounds as well.

| Pinned consecutive primes | Width | Four remaining nonterminal primes, first row | Four remaining nonterminal primes, second row | Common last prime | Apices |
|---:|---:|:---|:---|---:|:---|
| 6, through 13 | 11 | 101,137,193,229 | 103,131,199,227 | 359 | 1,3 |
| 7, through 17 | 12 | 29,137,167,229 | 31,131,173,227 | 241 | 3,1 |
| 8, through 19 | 13 | 59,89,271,283 | 61,83,277,281 | 337 | 3,1 |

All comparisons, including ties, agree within each pair. The top parity sheets agree, so parity agrees below. The top movement `(2,-6,6,-2)` cancels the first three top moments (orders 0,1,2), or equivalently the first four gap moments (orders 0 through 3), by summation by parts. No pair is a consecutive-prime row.

## Exact lower widths and terminal check

For n pinned initial entries plus the endpoint, three nonconstant gap moments leave no change if there are at most three unpinned entries: the equivalent three top moments give a Vandermonde system. The lower width is thus n+5. At that width the four free changes must equal h times (1,-3,3,-1), with h an integer. Parity requires h to be even. On one full sign sheet the apex is an integer linear form, so an apex difference of two also requires h to divide two. Swap the rows if necessary; only h=2 remains. Consequently an exhaustive scan of the four shifted prime pairs proves the listed endpoints minimal for these widths and prefixes, with no omitted amplitude.

In the replay a right edge is ordered from top to apex. Appending x updates it by successively taking |x-r_i|. Early comparison mismatch is permanent, so the branch can stop. At the terminal step work backwards from 1 or 3, taking r_i+v and, if nonnegative, r_i-v; traverse the old edge in reverse. This lists every possible last entry exactly.

```js
const bounds=[359,241,337];
for(const [k,B] of bounds.entries()){
 const n=k+6, pr=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;};
 const P=Array.from({length:B+1},(_,i)=>i).filter(pr),pin=P.slice(0,n),h=[2,-6,6,-2];
 function append(a,b,x,y){
   const l=[x],r=[y];
   for(let i=0;i<a.length;i++){
     x-=a[i];y-=b[i];if(Math.sign(x)!==Math.sign(y))return null;
     x=Math.abs(x);y=Math.abs(y);l.push(x);r.push(y);
   }
   return [l,r];
 }
 function back(l,z){
   let S=new Set([z]);for(const a of l.slice().reverse()){
     const T=new Set();for(const v of S){T.add(a+v);if(a>=v)T.add(a-v);}S=T;
   }return S;
 }
 let best=B+1, count=0;
 function root(l,r,j){
   if(j===h.length){
     for(const v of [1,3])for(const z of back(l,v)){
       if(z<=Math.max(l[0],r[0])||z>B||!pr(z))continue;
       const u=append(l,r,z,z);
       if(u&&u[0].at(-1)+u[1].at(-1)===4&&u[0].at(-1)!==u[1].at(-1)){
         if(z<best){best=z;count=0;}if(z===best)count++;
       }
     }return;
   }
   for(const x of P){const y=x+h[j];
     if(x<=l[0]||y<=r[0]||y>=B||!pr(y))continue;
     const u=append(l,r,x,y);if(u) root(...u,j+1);
   }
 }
 let a=[];for(const p of pin)a=append(a,a,p,p)[0];
 root(a,a,0);if(best!==B)throw Error([n,best,count]);console.log(n,best,count);
}
```

This crosses the [pinned-five width-ten threshold](https://github.com/eliottcassidy2000/math/blob/ed4f1378b6673cb40794703d7bc250c7a022a176/research/gilbreath-third-moment-width-ten-minimum-terminal-pinned-five.md) without changing the [finite-difference stencil](https://github.com/eliottcassidy2000/math/blob/fa8ec5421644d0db15e4f356a0c87de0687fb80e/research/riemann-gilbreath-third-moment-sharp-width-ten-all-prime.md), and is a distinct obstruction from the [prime-wheel local-period bound](https://github.com/eliottcassidy2000/math/blob/9128a241289f10dcd3d80112200d1bbe19aaa3b4/research/gilbreath-periodic-prime-tail-exact-cyclic-gap-budget.md).
