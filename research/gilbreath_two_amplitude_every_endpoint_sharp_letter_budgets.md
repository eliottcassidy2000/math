# Sharp letter budgets for routing to every allowed endpoint

This complements the atlas's [uniform Euclidean cooling word and its forced counts](https://github.com/eliottcassidy2000/abstract-structures/blob/563e3237983674d8df9ae14411af3b49c22002c6/abstract-concepts/gilbreath-shortest-two-amplitude-cooling-christoffel.md) and uses [Shannon's signed scheduling argument](https://github.com/eliottcassidy2000/abstract-structures/blob/ac0f260114ae90e4afb40a9dadf2844d5e56ca6d/abstract-concepts/gilbreath-post-merge-chronology-loss-and-signed-partition.md). It is not the uniform-word question: the order may depend on the marked entrance **and** exit.

## Theorem

Let 0<a<b be coprime. The fold with driver c sends x to |x−c|. Given exact budgets p copies of a and q copies of b, every integer entrance x in [0,b] can reach every integer exit y in [0,b] with
```
y ≡ x+pa+qb (mod 2)
```
if and only if **p≥b−1 and q≥a**. For arbitrary gcd g the result scales by g on the lattice of multiples of g, replacing a,b in the counts and parity test by a/g,b/g. It does not classify entrances off that lattice.

Thus one extra copy of the larger amplitude beyond the compulsory counts of the shortest uniform cooling word allows pointwise routing to the *whole* parity shelf, not just a choice of minimum or maximum. For amplitudes 3 and 8 the thresholds are seven 3s and three 8s; the uniform cooling word needs seven 3s and two 8s. Neither assertion says that the actual prime tape supplies these budgets or permits reordering.

## Necessity: signed residues and the last large letter

Any word unfolds a successful output into a relation `±y = x + (2i−p)a + (2j−q)b` for some 0≤i≤p and 0≤j≤q, allowing the sign of the entire relation to be reversed when needed. Start at x=0. The signed targets run through b prescribed-parity residues modulo 2b, while the b-letter contribution modulo 2b is fixed. At least b choices of i are required, so p≥b−1.

For exit y=b, the last letter must be b: a single a-fold has image inside [0,max(a,b−a)], strictly below b. A nonempty word is already required by p≥b−1. Immediately before this last b the height must be zero. For all entrances of the parity required for y=b, take both signs of x and use the zero relation for the remaining p,q−1 folds. These entrances supply all a residues of that parity modulo 2a (since b>a), while the possible contributions of the remaining b-letters number at most q. Thus q≥a.

## Sufficiency: a signed certificate with a reserved tail

It suffices to build schedules at p=b−1, q=a. Any excess letters can be used first, because their folds preserve [0,b] and shift only the required parity.

For given x,y of the appropriate parity, choose i uniquely in [0,b−1] so that the equation
```
−y = x + (2i−p)a + (2j−q)b
```
gives an integer j. This is possible because a is a unit modulo b. In fact 0≤j≤a−1: the numerator `2ab−(y+x+(2i+1)a)` is a multiple of 2b strictly between −2b and 2ab, which gives exactly those bounds.

Use the signed greedy rule on the certificate: starting from a running signed value s=x, take a remaining contribution of sign opposite to s; at zero choose either sign. Its absolute value then follows the actual fold. If stuck with remaining letters, they share the sign of s≠0, so the final signed target has the same sign with magnitude strictly above each remaining amplitude. This rules out a stall whenever the target has magnitude at most a. It also rules out a stall for a nonnegative target below b when **all remaining positive contributions are b**, since a negative stall cannot reach a nonnegative target.

If y≤a, apply the first rule directly to the certificate for −y. Otherwise put `K=floor((b−y)/a)` and `k=min(i,K)`. Reserve the tail consisting of one b then k copies of a. Its desired entrance is the nonnegative `δ=b−y−ka`; it will send δ to y. The certificate before this tail is
```
δ = x + (2(i−k)−(p−k))a + (2j−(q−1))b.
```
If i≥K then δ<a, so the first greedy rule applies. If i<K, then `0 < y+x+(2i+1)a < 3b` and this sum is a multiple of 2b. It equals 2b, so j=a−1. Also k=i: all unreserved a-contributions are negative and all unreserved b-contributions are positive. Here 0≤δ<b, so the second greedy rule applies. This constructs the marked route in both cases; a modular inverse finds i and then the schedule takes linear time in its output length.

## Replay

The following independently unfolds each constructed order at all allowed entrance/exit pairs for all coprime amplitudes with b≤46: 367,640 routes. An earlier bitset dynamic program computed the full attainable set and found the same unique componentwise minimal budgets for every coprime pair with b≤18.

```js
function gcd(a,b){return b?gcd(b,a%b):a;}
function route(a,b,x,y){
 const p=b-1,q=a,ks=p*a+q*b-y-x;
 let i=-1,j=-1;
 for(let t=0;t<b;t++)if((ks-2*t*a)%(2*b)===0){i=t;j=(ks-2*t*a)/(2*b);break;}
 if(i<0||j<0||j>=a)throw Error("signed certificate");
 let k=0, extra=[];
 if(y>a){
   const desired=Math.floor((b-y)/a);
   k=Math.min(i,desired);
   if(i<desired&&j!==a-1)throw Error("high-side certificate");
   extra=[b,...Array(k).fill(a)];
 }
 let plus=[i-k,j],minus=[p-i,q-j-(y>a?1:0)],word=[],s=x;
 while(plus[0]+plus[1]+minus[0]+minus[1]){
   const v=s>0?minus:s<0?plus:plus[0]+plus[1]?plus:minus;
   const u=v[0]>0?0:1;
   if(!v[u])throw Error("greedy obstruction");
   const h=u===0?a:b;
   s+=(v===plus?h:-h);v[u]--;word.push(h);
 }
 word.push(...extra);
 if(word.filter(c=>c===a).length!==p||word.filter(c=>c===b).length!==q
   ||word.reduce((u,c)=>Math.abs(u-c),x)!==y)throw Error([a,b,x,y,word]);
 return word;
}
let checks=0;
for(let b=2;b<=46;b++)for(let a=1;a<b;a++)if(gcd(a,b)===1)
 for(let x=0;x<=b;x++)for(let y=0;y<=b;y++)if(!( (y-x-a*(b-1)-b*a)&1)){
   route(a,b,x,y);checks++;
 }
if(checks!==367640)throw Error(checks);
```
