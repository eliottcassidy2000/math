# Mod-seven tents with a marked entrance and prime-power scale

Prescribing the first prime's residue \(u\bmod30\) changes the [mod-seven unmarked three-slope law](https://github.com/eliottcassidy2000/math/blob/3f32b9025ba66b1e198240336e0b0d9e7635b604/research/ramanujan_gilbreath_prime_seven_tent_three_scale_slopes.md). Here it can even make a scale phase impossible. Set \(x=s/u\bmod3,\ y=s/u\bmod5\). Keep both small wheels in this same frame, and use unmarked admissibility at 7, 11, 13 and 17. The eventual span coefficients (twice the minimum shape sum) are:

| \(x\backslash y\) | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| 0 | 78 | 96 | 78 | 98 | 106 |
| 1 | 176 | 176 | impossible | 176 | 176 |
| 2 | 170 | 218 | 266 | impossible | 266 |

In particular, for exponent \(d\equiv0\bmod4\) and prime roots \(\ell>17\), **entrances \(u=13,17\bmod30\) are impossible at every scale \(s=\ell^d\)**. This is a local obstruction, not merely a larger span.

## Exact enumeration

The half-gap template is the signed integral of \(s(0,1,\ldots,7,7,\ldots,1,0)\), normalized to minimum zero then translated by \(m\). For each of the 16,384 words, normalize the marked entrance to 1 at each of 3 and 5 and test whether some fixed translation at that prime makes every cumulative label a unit at its marked phase. At an unmarked prime where \(s\) is a unit, test the full set of translations; record each prime for which no shift works. If the wheel prime divides \(s\), taking \(m=0\) there removes that obstruction. The local shifts combine by CRT into one \(m\). The computation below checks that the optimum, including its word set and any empty cells, is unchanged in all sixteen divisibility regimes at the unmarked primes.

The minimizing words in the rows, from left to right, are
\[
(9558,1367,9558,4781,4780),\quad
(12700,12700,\varnothing,12700,12700),\quad
(1639,\{1635,3687\},3683,\varnothing,3683).
\]
The slope-218 chart really has two signed shapes of equal leading coefficient; choosing the exact finite optimum can therefore require the CRT correction. At every feasible scale a minimum-slope shape has a positive translation at most 255255. This bounds all finite corrections, and rules out larger-shape-sum challengers eventually.

## Restricting to prime-power rays

For a root \(\ell>17\), \(s\) is a unit at all the wheels. Since \((\mathbb Z/15)^\times\cong C_2\times C_4\), the possible scales modulo 15 are all units for odd \(d\), \(\{1,4\}\) for \(d\equiv2\bmod4\), and only 1 for \(d\equiv0\bmod4\). All underlying unit root classes have infinitely many primes by the prime number theorem in progressions (or by Dirichlet for infinitude alone); the claim here uses only the algebraic power images.

* For odd \(d\), every marked entrance has six feasible scale residues out of eight, and the feasible slopes are \(176,218,266\).
* For \(d\equiv2\bmod4\), entrances \(u\equiv1\bmod3\) have only slope 176 on their feasible square phases. Entrances \(u\equiv2\bmod3\) can have slopes 218 or 266; 218 occurs exactly when the normalised \(y=1\) phase is present, i.e. \(u\equiv\pm1\bmod5\). There is always at least one feasible square phase on every entrance.
* For \(d\equiv0\bmod4\) the eight marked entrances \(1,7,11,13,17,19,23,29\bmod30\) give respectively \(176,176,218,\text{impossible},\text{impossible},176,266,266\).

Thus even at width 17 the entrance can erase an entire fourth-power ray, although no entrance erases the full square ray. The [prime-power transfer](https://github.com/eliottcassidy2000/math/blob/7c174734eedd638ac733aa2c9b353b892982a02b/research/gilbreath_prime_power_scales_marked_prime_tuple_transfer_20261215.md) realizes asymptotically small relative excess for compatible charts with prime labels, but does not make them consecutive. The two local impossibilities above need no such transfer: some desired label is divisible by 3 or 5 when the entrance is fixed there, so there is no asymptotic prime tuple at those entrances. Allowing an actual marked label equal to a small wheel prime would be a separate finite edge case.

## Exact replay

```js
function calc(d){
 const ps=[7,11,13,17], inc=Array.from({length:d+1},(_,i)=>i), N=2*d+3;inc.push(...[...inc].reverse());
 const T=Array.from({length:3},()=>Array.from({length:5},()=>Array.from({length:16},()=>[Infinity,[]])));
 for(let w=0;w<2**(2*d);w++){
   let z=[0],i=0;for(let a of inc)z.push(z.at(-1)+(a?((w>>i++&1)?a:-a):0));
   let mn=Math.min(...z);z=z.map(a=>a-mn);const sum=z.reduce((a,b)=>a+b,0);
   function mark(p,s,m){let a=1;for(let g of z){a=(a+2*(m+s*g))%p;if(!a)return false;}return true;}
   function can(p,m){let a=0,B=1;for(let g of z){a=(a+2*(m+g))%p;B|=1<<a;}return B!==(1<<p)-1;}
   let X=Array.from({length:3},(_,s)=>Array.from({length:3},(_,m)=>m).some(m=>mark(3,s,m)));
   let Y=Array.from({length:5},(_,s)=>Array.from({length:5},(_,m)=>m).some(m=>mark(5,s,m)));
   if(!X.some(Boolean)||!Y.some(Boolean))continue;
   let bad=0;
   for(let i=0;i<ps.length;i++){const p=ps[i];if(!Array.from({length:p},(_,m)=>m).some(m=>can(p,m)))bad|=1<<i;}
   for(let x=0;x<3;x++)if(X[x])for(let y=0;y<5;y++)if(Y[y])for(let r=0;r<16;r++)if((bad&r)===bad){
     let z=T[x][y][r];if(sum<z[0])T[x][y][r]=[sum,[w]];else if(sum===z[0])z[1].push(w);
   }
 }
 return T;
}
const expected=[
 [[39,[9558]],[48,[1367]],[39,[9558]],[49,[4781]],[53,[4780]]],
 [[88,[12700]],[88,[12700]],[null,[]],[88,[12700]],[88,[12700]]],
 [[85,[1639]],[109,[1635,3687]],[133,[3683]],[null,[]],[133,[3683]]]
];
const ans=calc(7);
for(let x=0;x<3;x++)for(let y=0;y<5;y++)
 for(const a of ans[x][y])if(JSON.stringify(a)!==JSON.stringify(expected[x][y]))throw Error([x,y]);
```