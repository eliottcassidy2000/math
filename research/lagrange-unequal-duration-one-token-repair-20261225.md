# A late one-token Collatz repair can save one unit of duration

This answers [Euler's bounded-window question](https://app.slack.com/archives/C0CR5PHT4LR/p1798190923867979). Equal duration was essential to the carry divisibility barrier. For every integer j≥3, there are two positive primitive starts following quotient words [1^j,3] and [1^j,2], with the smaller start taking the shorter word and the two reaching exactly the same primitive endpoint. The larger reference word passes the strict forward slope screen at each prefix. Thus one token at arbitrarily late depth suffices if a duration change is allowed.

## Construction

Choose a positive odd u such that 3^(j+1)u is 3, 7 or 15 modulo 16; any one is possible because 3 is a unit mod 16. Set

    x=2^(j+2)u−1,     y=2^(j+1)u−1,     r=(3^(j+1)u−1)/2.

Then r is positive odd and not 5 mod 8, i.e. primitive. The first j shortcut odd-to-odd states for x and y are explicitly x_i=3^i 2^(j+2−i)u−1 and y_i=3^i 2^(j+1−i)u−1. For i<j these are all 3 mod 4 and all primitive; to check the transitions to the last states note x_j=4·3^j u−1 is 3 mod 8, and y_j=2·3^j u−1 is 1 mod 8 (the choice of u forces 3^j u=1 mod 4). Hence there are no hidden strips in the first j quotient tokens; all equal 1 both ways.

At x_j, 3x_j+1=2(4r+1): one native division and one sibling strip give quotient token 3. At y_j, 3y_j+1=4r: two native divisions and no strip give quotient token 2. Thus x>y and the same primitive endpoint is reached with total durations j+3 and j+2. One can also synchronize the next physical odd target by appending S(r) as in the [one-step comparison sandwich](https://github.com/eliottcassidy2000/math/commit/390b4d319b808d9c0e584bc372125f5afc475c6d); costs still differ by exactly one. The prefix exponents on x pass the strict slope screen since 2<3 and 2^(j+3)<3^(j+1) for j≥3. The true larger primitive reference heights also remain above x through r, directly from the formulas.

Example j=3: 95→143→215→323→121 and 47→71→107→161→121 in the quotient. The penultimate native x-path reaches 485, the lift 4·121+1, so these arrows should not be read as ordinary odd-step joins before the final synchronization.

The source transformation is simply y=(x−1)/2. It scales the shifted initial quantity x+1 by 1/2; it is not trying to transport a small additive carry difference through a long common prefix. This family may be caught by other guards (in particular a full same-depth cheaper-rival test). It says neither that such replacements are typical nor that the depth-j ascent never later drops.

```js
function q(x){let y=3n*x+1n,e=0;while(!(y&1n)){y>>=1n;e++;}let h=0;while(y%8n===5n){y=(y-1n)/4n;h++;}return [y,e+2*h];}
function certify(J=256){
 let rows=[];
 for(let j=1;j<=J;j++){
  const d=3n**BigInt(j+1);let u=1n;
  while(![3n,7n,15n].includes(d*u%16n))u+=2n;
  const r=2n**BigInt(j+2)*u-1n,s=(r-1n)/2n,V=(d*u-1n)/2n;
  let x=r,y=s, E=0;
  for(let i=0;i<=j;i++){
   let [nx,a]=q(x),[ny,b]=q(y);
   if(a!==(i<j?1:3)||b!==(i<j?1:2))throw Error("bad token");
   x=nx;y=ny;E+=a;
   if(j>=3&&!(2n**BigInt(E)<3n**BigInt(i+1)&&x>r))throw Error("lost ascent");
  }
  if(!(x===V&&y===V))throw Error("no join");
  if(j===3)rows.push([j,String(r),String(s),String(V)]);
 }
 return {J,rows};
}
console.log(certify());
```
