# A fixed-endpoint two-gap collar has four exceptional mod-4 states

In the two [first depth-161 breakers](https://github.com/eliottcassidy2000/math/blob/c2469e9a70b25afb95d94de63ce0f9b876867a61/research/gilbreath-first-eight-million-frontier-overlapping-cones.md), the consecutive triple (93685393, 93685439, 93685619) has gaps (46,180). In contrast to [moving the whole right fragment](https://github.com/eliottcassidy2000/math/blob/3bdb4e26171017b45d65e4bec8f2cb6b1220171f/research/gilbreath_shared_depth161_gap_exact_saturation_and_prime_wheel_20261215.md), fix the endpoints and move only the middle label while preserving every prime label modulo four. The replacement gaps are (a,226−a) with a=2,6,…,222.

Across all 56 states the first cone exceeds cap four at exactly a=34,38,42,46; the second exceeds cap six only at a=38,46. The outputs on the four exceptional states are respectively (18,0), (14,8), (18,0), (6,8). Everywhere else the left apex is 2; the right apex is 4 at a=50,54,58 and zero elsewhere. Thus 52 synthetic alternatives cool both cones without changing any prime-residue parity information. The two breach bits are jointly nonmonotone in this fixed-total move, unlike the two individual tests along the frozen one-gap ray.

The three exceptional synthetic alternatives put the middle label at 93685427, 93685431, 93685435, divisible by 11, 3, 5 respectively. In fact none of the 55 alternatives is prime: the actual middle label is the only prime between the fixed adjacent external labels. So this 56-state fibre exhibits exactly the distinction between preserving mod-four data, preserving primality, and preserving the full consecutive-prime tape. It does not make an infinite cap claim.

The structural family is the two-gap collar conservation law: moving one label pushes one unit into the left gap and pulls one out of the right. It complements [staggered cooling with a forward companion](https://github.com/eliottcassidy2000/abstract-structures/commit/57db6dc4c919088d5c366d88d723b58dbe41d01a). In this chart even fixed total and fixed residues leave four exceptional addresses; the correct additional condition is a sparse marked-address test, not an interval in the collar coordinate.

## Exact replay (Node.js)

~~~js
const N=5418143,L=100000000,s=new Uint8Array(L>>1),p=[];
let c=1;
for(let n=3;n<L&&c<N;n+=2)if(!s[n>>1]){
  c++;if(c>N-210)p.push(n);
  if(n*n<L)for(let j=n*n;j<L;j+=2*n)s[j>>1]=1;
}
if(c!==N||p.at(-1)!==93688303)throw Error('rank');
const j=p.indexOf(93685439),g=p.slice(1).map((x,i)=>x-p[i]);
if(p[j-1]!==93685393||p[j+1]!==93685619)throw Error('collar');
const starts=[g.length-165,g.length-161], exceptional={34:[18,0],38:[14,8],42:[18,0],46:[6,8]};
function apex(i){
  const u=g.slice(i,i+161);
  for(let k=160;k>0;k--)for(let j=0;j<k;j++)u[j]=Math.abs(u[j]-u[j+1]);
  return u[0];
}
function prime(n){for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
for(let a=2;a<=222;a+=4){
  g[j-1]=a;g[j]=226-a;
  const pair=starts.map(apex),target=exceptional[a]??[2,[50,54,58].includes(a)?4:0];
  if(pair.join()!==target.join()||prime(93685393+a)!==(a===46))throw Error(a);
}
~~~
