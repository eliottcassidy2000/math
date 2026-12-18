# The Gilbreath max/address register has degree c+1 at every cap c≥2

For a length-n word of gates a∈{0,…,c}, run the folds y↦|y−a| on each entering y∈{0,…,c}. Keep the endpoint, maximum (including time zero) and last address of that maximum for each input. In the [fixed-cap census](https://github.com/eliottcassidy2000/math/blob/f58b362e34da3fa1efeee552cdc095f34803a71b/research/gilbreath-cap-limited-fold-register-all-length-census.md) the resulting table count N_c(n) is eventually polynomial, with degree at most c+1. The exact small-cap calculations show equality for caps 2,3,4.

**Theorem:** the degree is **exactly c+1 for every c≥2**. Put L=4 if c=2 and L=2c−1 if c≥3. For n≥L,
```
N_c(n) ≥ binom(n−L+c+1,c+1).
```
Consequently the optimal exact register takes (c+1) log₂ n+O_c(1) bits. Cap one is exceptional, with degree one in the original census.

## A short word that gives every entering height its own last address

Write m=floor(c/2), b=ceil(c/2). Define U by writing c−1 once, then writing every integer from c−2 down through b twice in descending order. For even c≥4 use U U followed by m−1. For odd c≥3 use U U followed by m,m,m. At c=2 use (1,2,2,1), which gives the three rows (0,1,3), (1,2,2), (0,2,0), in order (endpoint,maximum,last address). The words have the claimed lengths.

A paired gate (a,a) never changes a starting value y≤a; it visits a−y in between. It sends y=a+1 to a−1. After the first reflection in U all carries are at most c−1; after the pair labelled a they are at most a. Thus the paired descent clips by twos until the value is at most b.

- For initial x<m, the first reflection gives the maximum y=c−1−x≥b. Its last occurrence within U is exactly at step 1+2x: the pair labelled y is the last that can preserve it (or there is no such pair, when x=0). The value at the end of U is b or b−1. The second reflection sends this into {m−1,m}, and the pairs thereafter keep it there at their endpoints, with intermediate values at most b−1. This never attains the old maximum, except for the potential equality y=m in the even case. In that case y ended the first U at m, so the second reflection sends it to m−1, and its intermediate values are also at most m−1.
- For b≤x<c, the first reflection sends x to c−1−x≤m−1. The first block preserves that value at pair endpoints; its intermediate values are at most x−1. Then the second reflection sends it back to x. In the second U its last visit to x is at relative step 1+2(c−1−x), by the same clipping argument. This gives distinct marked addresses in the second block.
- At even c those two ranges cover x<c. The final m−1 fold leaves all x<c strictly below their maxima, which are at least m≥2. At odd c the missing input is x=m. It ends each U at m without ever exceeding m, and the three final m gates visit 0,m,0. Its last mark is therefore the second of those three gates. All other x<c enter that suffix at m−1, m, or m+1, and have maxima at least m+1. The suffix never revisits any of their maxima. Finally x=c has its last maximum at time zero, as every gate and every later carry is below c.

This gives c+1 distinct last addresses and leaves every terminal height strictly below its own maximum.

## Padding makes the addresses independent

Insert any number of zero gates just after each marked time, including time zero if used. Insert the rest at the end. Zero is the identity fold; at a marked time its padding extends precisely that last-visit timestamp, along with shifting subsequent marks, and preserves the terminal data. The differences between the new and old ordered marked addresses give the cumulative padding in these slots, so the binomial number of allocations gives distinct tables. End padding cannot move a last mark since all terminal states are strictly below their own maxima. The simple address count from the original census gives the matching upper exponent.

This is a bounded fold-block result. It quantifies the cost of retaining every possible entering-height response, not a cap on arbitrary prime gaps or a global Gilbreath proof. The [sharp fragmentation example](https://github.com/eliottcassidy2000/math/blob/6c3defd3e20cb258deeffdee278819bed3c587c7/research/gilbreath-cap-safe-gap-sharp-fragmentation.md) uses the same absolute fold in the opposite direction (preimages at one threshold), rather than marking every entering trajectory.

## Replay of the construction for caps 2–100

```js
function base(c){
 if(c===2)return [1,2,2,1];
 const m=Math.floor(c/2), U=[c-1];for(let a=c-2;a>=Math.ceil(c/2);a--)U.push(a,a);
 return c%2?[...U,...U,m,m,m]:[...U,...U,m-1];
}
function run(w,x){
 let m=x,last=0;for(let i=0;i<w.length;i++){x=Math.abs(x-w[i]);if(x>=m){m=x;last=i+1;}}return [x,m,last];
}
for(let c=2;c<=100;c++){const W=base(c),T=Array.from({length:c+1},(_,x)=>run(W,x));
 if(new Set(T.map(v=>v[2])).size!==c+1||T.some(([x,m])=>x>=m))throw Error(JSON.stringify({c,W,T}));

}
```
