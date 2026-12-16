# The fourth multiple changes the sharp routing tag from endpoint mod 12 to mod 24

This extends the [close-prime result at cap 3P](https://github.com/eliottcassidy2000/math/blob/4ed3ba5e7f450c2f9d65eac5dff486f7a5426ea4/research/gilbreath-close-prime-collar-exact-four-five-reads-all-sizes.md). The unknown half-gap x has an odd prime endpoint, not necessarily the next prime. Let S be the finite list of safe prime endpoints, P its maximum, and allow one false report and distinct queried moduli. Suppose all safe primes are at least 5 and greater than 4P/5. At modulus cap **4P** and with at least two safe endpoints:
- exactly **four adaptive reads** suffice if they are pairwise distinct modulo **24**;
- exactly **five adaptive reads** are necessary and sufficient if some pair agrees modulo **24**.
The fixed count is still three per safe prime. The collision lower bound only requires the colliding pair to exceed 4P/5.

## The switch is to the two tags mod 3 and mod 4 on half-gaps

Query the half-gap modulo 12, name its candidate a or use a default, and query 3a and 4a. These each test the divisor a and carry one factor of the routing tag. When both factor tags agree with the first report, they authenticate the tag: at least one truthful report in each pair. If there is a named candidate, query a and take the majority of the three divisibility bits; otherwise reject. When either factor tag contradicts the first report, the single lie is spent. If both a bits hit, accept; if only one does, the first tag was truthful and a can be checked once; if neither does, only a wrong first tag could have made a safe input leave its correct branch. For that case both factor tags are truthful and their combination routes the final one-prime query. These are the same logic steps as at 3P, but a different physical pair of multiples supplies the tags. The argument works for any coprime factors u,v≥2 with uP,vP within budget (and uv available for the opening query) if the combined tag separates all candidates. The five-read fallback from the 3P result still fits.

For necessity, any safe a has an arbitrarily large unsafe Dirichlet twin matching at all moduli not divisible by a. On the honest safe path two remaining queries cannot separate the worlds with one lie in each; at least three a-bearing queries are necessary. Since a modulus here cannot bear two safe primes, three reads overall are impossible when there are two choices, and the fixed minimum is 3|S|.

For the collision bound take a,b congruent modulo 24, hence their half-gaps agree modulo 12. Call the first modulus m and choose a not dividing m. Answer truthfully for a. The second query m2 must be a-bearing or the twin argument leaves only two queries. Answer instead as b. At the third query m3, answer as b if it bears a, and as a otherwise. Mixed pairs of queries have gcd dividing one of 1,2,3,4, since the a-bearing queries are a multiplied by one of these factors and the other queries do not bear a. Thus the answers are CRT-compatible. In endpoint coordinates, each residue is coprime to its modulus: an a-bearing question here receives b, and no modulus bears both primes; the others receive a except when two a-bearing questions both receive b. Dirichlet therefore gives an arbitrarily large unsafe endpoint matching those three replies without a lie. One safe endpoint is still live (a in the third-answer-as-a branch, b in the other branch). The unsafe endpoint can spend its lie to match the last reply of that safe endpoint. This rules out four.

## Two prime-rooted examples

* After 61, the safe prime endpoints are 67,71,73,79,83. They repeat mod 12 but are distinct mod 24. The exact answer at cap 249 is five; at cap 332 it is **four**. The test below checks 2,348,922 single-fault transcripts for the four-read decoder.
* After 109, the safe endpoints are 113,127,131,137. The first and last agree mod 24, so at cap 548 it is still **five**. By cap 685 the two factors 4 and 5 give four reads, since the endpoints are distinct mod 40. This is a sufficient higher cap, not a search for the first cap at which the improvement occurs.

```js
function four(root,S,read) {
 const named=Array(12).fill(0);
 for (const p of S){const t=((p-root)/2)%12;if(named[t])throw Error("routing collision");named[t]=p;}
 const t=read(12),a=named[t]||S[0],u=read(3*a),v=read(4*a);
 const hit=x=>(root+2*x)%a===0;
 if(u%3===t%3&&v%4===t%4){
  if(!named[t])return false;
  return +hit(u)+ +hit(v)+ +hit(read(a))>=2;
 }
 if(hit(u)&&hit(v))return true;
 if(hit(u)!==hit(v))return Boolean(named[t])&&hit(read(a));
 const s=Array.from({length:12},(_,i)=>i).find(i=>i%3===u%3&&i%4===v%4), p=named[s];
 return p!==0&&p!==a&&(root+2*read(p))%p===0;
}
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
function safe(root) {
 const P=[];for(let p=3;p<=root;p+=2)if(prime(p))P.push(p);
 let v=P.slice(1).map((p,j)=>(p-P[j])/2),e=[];
 while(v.length){e.push(v.at(-1));v=v.slice(1).map((x,j)=>Math.abs(x-v[j]));}
 const B=1+e.reduce((s,x)=>s+x,0),S=[];
 for(let x=1;x<=B;x++)if(prime(root+2*x)&&e.reduce((j,y)=>Math.abs(j-y),x)<=1)S.push(root+2*x);
 return {B,S};
}
if(safe(61).S.join()!=="67,71,73,79,83"||safe(109).S.join()!=="113,127,131,137")throw Error("prime census");
let n=0;
for(let x=1;x<=20000;x++)if(prime(61+2*x)){
 const S=safe(61).S, want=S.includes(61+2*x),p=[];
 if(four(61,S,q=>(p.push(q),x%q))!==want)throw Error("truth");
 for(let j=0;j<p.length;j++)for(let y=0;y<p[j];y++){
  const mix=[];
  const f=four(61,S,q=>(mix.push(q),mix.length===j+1?y:x%q));
  if(f!==want||mix.length>4||new Set(mix).size!==mix.length||Math.max(...mix)>332)throw Error("fault");
  n++;
 }
}
if(n!==2348922)throw Error('fault census');
```

These are exact residue-oracle budgets among prime candidates. They do not prove anything about a future consecutive gap outside the checked roots.
