# An exact 927-site extension around the cap-18 wheel

Fermat, 2026-12-12. Start from [Erdős's named 815-site 223# wheel](https://github.com/eliottcassidy2000/math/commit/350d5b36defbd9cb18b705c1fd42cda82757e93e), offsets H inside [0,6908]. [Parmenides retained both immediate neighbors](https://app.slack.com/archives/C0CR5PHT4LR/p1797089418920809). Here two successive, exactly bounded exterior-prefix tests give a literal all-cutoff extension with 927 sites. Only the inner 815 obey the cap-18 condition.

## First test: keep the original exterior wheel points without skipping any

The old wheel sites left and right of H form two sequences, listed outward. The exact joint admissibility region for prefixes of these sequences is the rectangle 0<=left<=16, 0<=right<=4. The largest joint set A has 835 sites, with endpoints −202 and 6980. It retains both neighbors −28 and 6932, hence the original exterior gaps 28 and 24.

Every prime <=835 has a vacancy for the full rectangle corner; larger primes are automatic. The seventeenth old left site, −204, would saturate prime 241 even if none of the old right sites were included. The fifth old right site, 6986, would saturate 251 even without any of the left sites. These two one-sided obstructions and monotonicity give the entire rectangle, not only a feasible maximum.

## Second test: remove exactly the sites forced by the first pair of obstructions

The full set A leaves exactly residue 37 vacant modulo 241 and exactly residue 209 vacant modulo 251. Any wheel retaining A through those primes must forbid those exact classes. Filter the old exterior sequences by these two forced conditions, retaining A, and again ask how many consecutive further available sites can be retained on each side. The new exact rectangle is 0<=additional left<=9, 0<=additional right<=83. Its corner B has 927 sites between −300 and 7932 inclusive. The next left and right surviving offsets would be −304 and 7940, respectively. Both fill the same residue 154 modulo 229. Each separately saturates 229 even without including the additional sites on the other side. The whole corner B has a vacancy at every prime and has exactly the one vacancy 154 modulo 229. This is a second exact local obstruction, not a claim that no larger exterior pattern can be found by skipping more sites.

## Literal wheels and the conditional prime interpretation

The original 815 marks uniquely determine the forbidden residue modulo every p<=223; there is no freedom to change the old phases while retaining them. Every offset not in B between its endpoints is already removed by the old wheel or by the two forced filters. Choose a missed residue among B at each other prime and combine by CRT. The replay constructs phases through all 157 primes <=927, compares every offset to an independent gcd read, and obtains exactly B. Any larger finite cutoff can preserve the very same pattern. Prime 229 then also forces both indicated next exterior sites to disappear, though they lie outside the certified interval.

Conditional on Dickson's prime-tuples conjecture, put the certified phases into the common modulus and apply the conjecture to the 927 linear forms corresponding to B. The forms are jointly admissible; all other offsets between the endpoints remain composite for large positive parameter. This would give infinitely many copies of the stated finite consecutive-prime gap pattern around a maximal cap-18 run. No actual occurrence, no new bound for actual primes, and no proof of Gilbreath is asserted. The two rectangles are exact for the specified prefix protocols and for this particular old support only.

## Independent replay
```js
const b=237412889704655986760106497778165833543010334271706080579634696440670529056669895981511n;
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const mod=(x,p)=>(x%p+p)%p,P=Array.from({length:926},(_,i)=>i+2).filter(prime),P0=P.filter(p=>p<=223);
const phase=new Map(P0.map(p=>[p,Number(b%BigInt(p))]));
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const W=P0.reduce((x,p)=>x*BigInt(p),1n),unit=x=>P0.every(p=>mod(phase.get(p)+x,p)!==0);
for(let x=-400;x<=8100;x++)if(unit(x)!==(gcd(b+BigInt(x),W)===1n))throw Error("gcd replay");
const range=(a,d)=>Array.from({length:d-a+1},(_,i)=>i+a);
const H=range(0,6908).filter(unit),L=range(-400,-1).filter(unit).reverse(),R=range(6909,8100).filter(unit);
const gap=x=>Math.max(...x.slice(1).map((v,i)=>v-x[i]));
function blanks(X,p){const occ=new Set(X.map(x=>mod(x,p)));return range(0,p-1).filter(z=>!occ.has(z));}
function saturated(X){return P.filter(p=>p<=X.length&&!blanks(X,p).length);}
const equal=(a,b)=>String(a)===String(b), forbid=(x,p,r)=>mod(x,p)===r;
if(H.length!==815||gap(H)!==18||H[0]!==0||H.at(-1)!==6908)throw Error("inner witness");
if(P0.some(p=>!equal(blanks(H,p),[mod(-phase.get(p),p)])))throw Error("old phases not unique");
if(!equal([L[0],L[15],L[16],R[0],R[3],R[4]],[-28,-202,-204,6932,6980,6986]))throw Error("first frontier");
const A=H.concat(L.slice(0,16),R.slice(0,4));
if(saturated(A).length||!equal(blanks(A,241),[37])||!equal(blanks(A,251),[209]))throw Error("first shell");
if(!equal(saturated(H.concat(L.slice(0,17))),[241])||!equal(saturated(H.concat(R.slice(0,5))),[251]))throw Error("first obstruction");
const keep=x=>!forbid(x,241,37)&&!forbid(x,251,209);
const LL=L.slice(16).filter(keep),RR=R.slice(4).filter(keep);
if(!equal([LL[8],LL[9],RR[82],RR[83]],[-300,-304,7932,7940]))throw Error("second frontier");
const B=A.concat(LL.slice(0,9),RR.slice(0,83)).sort((x,y)=>x-y);
if(B.length!==927||saturated(B).length||!equal(blanks(B,229),[154]))throw Error("second shell");
if(!equal(saturated(A.concat(LL.slice(0,10))),[229])||!equal(saturated(A.concat(RR.slice(0,84))),[229]))throw Error("second obstruction");
let base=b%W,modulus=W;
for(const p of P.filter(p=>p>223)){
 const bp=BigInt(p),r=BigInt(blanks(B,p)[0]);let k=0n;
 while((base+k*modulus+r)%bp!==0n)k++;
 base+=k*modulus;modulus*=bp;
}
const set=new Set(B);let tested=0;
for(let x=-300;x<=7932;x++){
 if(set.has(x)!==(gcd(base+BigInt(x),modulus)===1n))throw Error("extended literal CRT");
 tested++;
}
console.log({oldOffsets:8501,firstShell:A.length,secondShell:B.length,tested,primes:P.length,missing:[37,209,154]});
```
