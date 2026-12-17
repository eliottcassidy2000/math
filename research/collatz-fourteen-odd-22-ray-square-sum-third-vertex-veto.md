# The fourteen-odd, 22-step Pell ray cannot add another pairwise square

On the [exhibited square-chord, square-rival ray with fourteen odds](https://github.com/eliottcassidy2000/math/blob/3e23aa80d17f3f9aa1c66c0a5b1a950ae1046263/research/littlewood-collatz-fourteen-odd-pell-cooling-split-terminal-nonsquare.md), call the main seed n, the second-cooling meeting y, and the square rival z. The chord n+y and the rival z are squares. Neither n+z nor y+z can also be square, and neither positive difference n−z nor y−z can be square. The extra three-term sum n+y+z is nonsquare too.

At the common exponent 2684 mod 9216, fix the Pell coordinates X=2048c, Y=9r, z=r² and u=(4c²+5)/4848505. Using the exact same exponent to form all marks, the unit stride fixes their residues at 11 and 13. The vetoes are:
```
mark       prime   nonsquare residue
n+z          11     2
y+z          13     7
n−z          13     5
y−z          11     7
n+y+z        13     2
```
If the ray takes a third cooling halving, its terminal odd landing is y′=y/2. The doubled unit stride (on this parity half of the ray) fixes n+y′=10, y′+z=7 and y′−z=6 mod 17, all nonsquares. In particular the terminal vertex does not inherit the square chord from the preceding meeting, even though the same square rival remains part of the arithmetic data.

These assertions concern the displayed Pell ray, not all 22-step solutions or the eventual first drop. In square-sum-graph language, the meeting carries the original edge n—y, but the third vertex z is isolated in the induced graph, and replacing y by y/2 in the three-halving branch deletes even that edge. This separates exact path geometry from square relations on the vertex labels.

## Replay
```js
const D=14545515n,e=[62165475726673982425678603004517676584303453569340922954907810707231738264771792835691424318137626n,16299891375034046129279218739865228093746610952934497217399670221736698020004057828236992393485n];
function mul([x,y],[a,b],m){return[(x*a+D*y*b)%m,(x*b+y*a)%m];}
function pow(n,m){let x=[1n,0n],a=e;while(n){if(n&1)x=mul(x,a,m);a=mul(a,a,m);n>>=1;}return x;}
const p0=[791896980254742280n,207636708438013n];

const M0=4848505n;
function inv(a,p){for(let i=1n;i<p;i++)if(a*i%p===1n)return i;throw Error('inv');}
const mod=(a,m)=>(a%m+m)%m;

function marks(p,j,split){
 const stride=pow(split?18432:9216,p),start=mul(p0,pow(2684+(split?9216*j:0),p),p),a=inv(2048n%p,p),b=inv(9n%p,p),d=inv(M0%p,p),c=inv(2n,p);
 let V=start,H=[];
 do {let q=V[0]*a%p,m=V[1]*b%p,u=mod((4n*q*q+5n)*d,p),n=mod(16384n*u-1n,p),y=mod((3n**14n*u-1n)*c**BigInt(2+(split?j:0)),p),z=m*m%p;
 H.push([n+z,y+z,n-z,y-z,n+y+z,n+y].map(t=>String(mod(t,p))));
 V=mul(V,stride,p);
 }while(String(V)!==String(start));
 return H;
}
for(const [p,j,split,v] of [
 [11n,0,false,["2","6","3","7","3","9"]],
 [13n,0,false,["11","7","5","1","2","6"]],
 [17n,1,true,["4","7","3","6","10","10"]]
]){
 const H=marks(p,j,split);
 // Assert only the residues used in the argument.
 const indices=p===11n?[0,3]:p===13n?[1,2,4]:[1,3,5];
 if(H.some(w=>indices.some(i=>w[i]!==v[i])))throw Error([p,H]);
 const sq=new Set;for(let a=0n;a<p;a++)sq.add(String(a*a%p));
 if(indices.some(i=>sq.has(v[i])))throw Error('square residue');
}
```
