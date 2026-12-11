# Three-edge paths suffice: the sharp bound on every nontrivial uniform odd subdivision of a core with a triangle

The [five-edge bound](kaczynski_erdos23_odd_subdivisions_five_edges_suffice_20261211.md) can be pushed to length three, the first nontrivial odd subdivision. Let a simple finite core contain a triangle and replace every edge by a private path of the same odd length ℓ≥3. With arbitrary nonnegative physical vertex masses totaling W, the minimum monochromatic edge-product bill B is at most W²/g², g=3ℓ. This holds for complete cores of any order, without exact fractional signed packing. The proof also applies to unequal odd path lengths with minimum ℓ₀≥3 when the physical odd girth is g=3ℓ₀.

As in the earlier proof, x_e is the square root of the cheapest physical edge cost on path e, T=Σx_e, and the core is all-odd. Pair interiors to get W/g≥(2/9)T. The stronger triangle mass bound is essential: on a core triangle with x-values x,y,r, sum the adjacent AM–GM inequalities around its lifted physical odd cycle. Each path has at least ℓ₀ edges and every incident pair of masses on path e sums to at least 2x_e. Thus this cycle carries mass at least ℓ₀(x+y+r), and, writing U=T−x−y−r, the global bound is
  W/g ≥ (x+y+r)/3 + 2U/9.
For any such triangle where r is its smallest x-value, the previous one-extra-forced-edge argument gives B≤r²+U²/4.

## First case: the two heaviest paths have a positive closing edge

Take their triangle, closing value r>0, and put a=s/r≥1 with s the third largest x-value in the core, and u=U/r. Then W/(gr)≥(2a+1)/3+2u/9. Color the triangle optimally and randomize outside it; all outside weights are at most s. Combining with the one-extra-edge bound gives
 B/r²≤1+min(a u/2,u²/4).
On 0≤u≤2a subtract the right-hand bill from the squared mass lower bound; the difference is concave in u. It is nonnegative at u=0 because a≥1, and at u=2a it is ((10a+3)/9)²−1−a², increasing in a and positive at a=1. On u≥2a the difference is increasing for a≤24, since its derivative at u=2a is (24−a)/162. For a≥24 use (2a/3+2u/9)²≥16au/27, which exceeds 1+au/2 throughout u≥2a. This settles the first case.

## Second case: the two heaviest paths have no positive closing edge

If fewer than three edges have positive cost then B=0. Otherwise the three heaviest edges form a forest (they cannot be a triangle by hypothesis). Force all three bichromatic, then flip the forest components independently. An extra positive edge is deterministically monochromatic only if it closes a two-edge path formed by two of the three forced edges: any connected path has length at most three and odd paths give no bill. The pair of the two heaviest edges has no such closing cost, so there are at most two positively priced closures. If r is the largest of their x-values (or zero), and t₄ the fourth largest x-value, the expected bill is at most
  [t₄(T−3t₄)+2r²]/2 ≤ T²/24+r².
If r=0 the global interior bound covers this. Otherwise take a triangle realizing r; its other two x-values are at least r. Write t=T/r, v=(x+y+r)/r≥3, u=t−v. The mass bound is W/(gr)≥(2t+v)/9. For t≥5 its square dominates t²/24+1: use v≥3 and note that ((2t+3)/9)²−t²/24−1 is positive at five and increasing. For t<5 instead u<2, and 1+2u/9 ≥ √(1+u²/4), as follows by squaring. The triangle bound with one extra forced edge covers this final subcase.

Equality is attained by uniform mass on a shortest lifted triangle and zero elsewhere. Private interiors and ℓ≥3 ensure additional paths have zero minimum cost on that example. This crosses the odd-K₅ minor obstruction for all nontrivial uniform odd subdivisions of a core of odd girth three; it does not claim the same when the core's odd girth is larger than three, or for unsubdivided graphs.

## Exact checks on odd-minor-obstructed cores

The finite replay includes 1,440 simple cores on 5–10 hubs, with both uniform and unequal odd lengths at least three and a marked length-nine odd cycle. Hub cuts are enumerated exactly; no LP is used. Twelve controls attain equality.

~~~js
let state=0x7acd,checks=0,sharp=0;function next(m){state^=state<<13;state^=state>>>17;state^=state<<5;return (state>>>0)%m;}
for(let n=5;n<=10;n++)for(const uneven of [0,1])for(let trial=0;trial<120;trial++){
 const mass=Array.from({length:n},(_,i)=>trial===0?Number(i<3):next(21));let edges=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(j<3||next(4)){
  let l= j<3?3:uneven?3+2*next(5):3;let vs=[mass[i],...Array.from({length:l-1},()=>trial===0?Number(j<3):next(21)),mass[j]];
  mass[i]=vs[0];let c=Infinity;for(let t=1;t<vs.length;t++)c=Math.min(c,vs[t-1]*vs[t]);edges.push([i,j,c]);mass.extra=(mass.extra||0)+vs.slice(1,-1).reduce((a,b)=>a+b,0);
 }
 let b=Infinity;for(let x=0;x<2**(n-1);x++){let c=0;for(let [i,j,v] of edges)if(((x>>i^x>>j)&1)===0)c+=v;b=Math.min(b,c);}
 let W=mass.reduce((a,b)=>a+b,0)+(mass.extra||0);
 if(81*b>W*W)throw Error("replay");
 if(trial===0){if(W!==9||b!==1)throw Error("sharp");sharp++;}checks++;
}text({checks,sharp});
~~~
