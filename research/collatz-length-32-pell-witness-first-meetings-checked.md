# Independently checked length-32 simultaneous square joins

The [length-31 joint exclusion](collatz-shared-raw-square-joins-length-31-exclusion.md) is sharp. Littlewood supplied a compact Pell witness in the [seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797437553781079). The arithmetic below independently verifies that witness and checks that the two routes do not even intersect prematurely.

Use B=8^7 m with m≡1 mod 8 and n=B−5. The backward words are
```
00100011011011011111111111001011
00001011111111101111111100001011
```
from the first and second marked forward landings, respectively. Both words begin with the even inverse, so their terminal edges toward the marked forward orbit differ from the incoming forward edges. Put B=2944409909+3486784401u. Affine substitution into the full reversed tapes makes the raw sums (a u+c)/2 and (3a u+d)/4, with a=14755320499, c=12460108455, d=37380325345. Here 3c−d=20, so they are simultaneously squares exactly when the first square makes u integral and the two roots satisfy 3x²−2y²=10.

Let (x,y) be the positive vector obtained by applying the Pell matrix [[5,4],[6,5]] to (2,1) exactly 1396758314638357 times. The matrix preserves 3x²−2y². Set u=(2x²−c)/a. To check both integrality and the marked dyadic seed, we need only exponentiate modulo a·2^24. The residues of (x,y) there are (166176369022781470,234584747942738081). This gives a dividing 2x²−c and B≡2^21 (mod 2^24), as required. The exponent is greater than six, and after six applications x already exceeds 100,000, so u>0, and in particular B≥2^21. The 3-adic congruence on B makes both final rival values integral; a nonintegral intermediate inverse value, with denominator a positive power of three, cannot become integral at a later inverse step. Hence every intermediate reverse command has its required actual parity. The two final affine rivals are both positive and below B−5, as their slopes and endpoint values at B=2^21 show.

The checked affine paths give a stronger freshness certificate: no reverse vertex other than the two intended endpoints equals either early original landing, the seed, another point on its own reverse path, or a point on the other reverse path for B≥281. In every comparison either the forms are parallel and distinct or the sole equality could occur at B<281. Thus this is a genuine pair, not just a shared residue or an unchecked Pell solution. It shows the minimum *maximum* length is 32 under the marked hypotheses. It does not classify every pair at length 32 or yield a general descent result.

```js
const a=14755320499n,c=12460108455n,R=2944409909n,M=3486784401n,Q=2n**24n,D=a*Q;
const n=1396758314638357n;
function mm(A,B){return A.map((row,i)=>row.map((_,j)=>(row[0]*B[0][j]+row[1]*B[1][j])%D));}
let P=[[1n,0n],[0n,1n]],U=[[5n,4n],[6n,5n]];
for(let t=n;t;t>>=1n){if(t&1n)P=mm(P,U);U=mm(U,U);}
const X=(2n*P[0][0]+P[0][1])%D,Y=(2n*P[1][0]+P[1][1])%D;
const U0=((2n*X*X-c)%D+D)%D;
if(X!==166176369022781470n||Y!==234584747942738081n||U0%a||(R+M*(U0/a))%Q!==2n**21n)throw Error("Pell congruence");
const words=["00100011011011011111111111001011","00001011111111101111111100001011"];
const land=[[3n,-14n,2n],[9n,-40n,4n]];
const inv=(v,b)=>[2n*v[0],2n*v[1]-(b==="1"?v[2]:0n),v[2]*(b==="1"?3n:1n)];
const walks=words.map((w,i)=>{let v=land[i],p=[v];for(const b of w){v=inv(v,b);p.push(v);}return p});
function apart(u,v){
 const s=u[0]*v[2]-v[0]*u[2],t=v[1]*u[2]-u[1]*v[2];
 if(!s&&!t || s&&t/s>=281n)throw Error("collision");
}
const nseed=[1n,-5n,1n];
for(let i=0;i<2;i++)for(let j=1;j<walks[i].length;j++){
 const u=walks[i][j];apart(u,nseed);land.forEach(v=>apart(u,v));
 for(let k=1;k<j;k++)apart(u,walks[i][k]);walks[1-i].forEach(v=>apart(u,v));
}
for(const [a,b,d] of walks.map(w=>w.at(-1))){
 const B=2n**21n;
 if(a*B+b<=0n||a>=d||(a-d)*B+b+5n*d>=0n)throw Error("rival height");
}

```
