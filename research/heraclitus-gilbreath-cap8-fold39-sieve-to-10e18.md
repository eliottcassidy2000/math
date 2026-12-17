# The six cap-eight fold-39 signatures force consecutiveness and are absent through 10^18

[Parmenides's marked wheel census](https://github.com/eliottcassidy2000/abstract-structures/blob/35059eba939f157f751f062cfa5e750da827cb0a/research/gilbreath-fold39-cap6-empty-cap8-six-wheel-signatures.md) leaves six possible 40-gap words above 19 when every supporting full gap is at most eight. They are three forward words and their reverses, all with half-span 94. This note gives their exact starting classes, checks **every** interior would-be prime site, and excludes the six words through a finite horizon with ordinary residue arithmetic.

## Exact start classes and the holes between marked sites

Let x be the first prime, and let A contain the 41 cumulative half-offsets of the word, beginning at zero. The forward half-coordinates x/2 are all 58 modulo 15015 and 5 modulo 17, and are respectively 5, 8, 15 modulo 19. All are 6 modulo 23. The half-coordinate here means multiplication by the inverse of 2 in the odd modulus; x itself is odd. The necessary full start residues modulo 223092870 = 2·3·5·7·11·13·17·19·23 are

```
word       forward x        reversed x       integer half-gap fold 39
A          148543511         74549171         1
B           19384481        203708201         1
C           89834861        133257821         0
```

Only these words are under consideration; a reversal negates all offsets relative to the opposite end, so its start class is −x−188. Reversal preserves the single folded value.

Crucially, the marked positions are **all** the candidates on the 19-wheel inside the physical block. After sieving by 3,5,7,11 (parity already fixed), the only unmarked half-offsets still standing are respectively {46,90}, {46,49}, {4,46}. Prime 13 removes 46 in all three lists. Prime 17 removes none of the remaining holes, and prime 19 removes all three respective last holes. Thus no extra composite-covering progression is needed. Once all 41 marked values are prime above 19, they are consecutive inside the block. The prime-23 condition on the marked values then supplies the last class restriction above. The only possible starting prime above 19 but not above 23 is 23; its next 40 gaps do not have the cap (for example 113 to 127 is a gap of fourteen).

This gives a conditional occurrence statement in the other direction. For each class r and modulus M=223092870, the 41 forms M t+r+2A_i are an admissible family: for primes dividing M each constant is nonzero, and for primes not dividing M admissibility follows from the word's residue check in the source (for primes exceeding the span it follows directly from the number of sites). Dickson's conjecture would therefore realize each of the six words infinitely often as a sequence of consecutive prime gaps. This is conditional; the sieve does not supply an unconditional occurrence. In particular the exact integer half-gap fold is zero in the third word, but this says nothing about the distinguished first entry in Gilbreath's conjecture.

## No capped occurrence ending at or below 10^18

For t≥0 with M t+r+188<=10^18, apply a quotient sieve through prime 199. The number of surviving t per row after 53 and 97 is, in forward A,B,C then reversed A,B,C order,

    after 53: 6969, 9406, 6915, 7157, 9431, 6982
    after 97:    4,   15,   11,   10,   13,    6
    after 199:  0,    0,    0,    0,    0,    0.

All represented values here exceed 199, so there is no exception where a site divisible by a testing prime equals it. Thus no fold-39 entry with full supporting gap cap eight and first prime above 19 can end by 10^18. The use of “ending” fixes the boundary of the finite check. No exclusion of larger input gaps or of unbounded starting locations follows.

## Exact quotient replay

```js
const words=[
"1212313212331333234231243242313321234321",
"1212313212331333234233432423133212342121",
"1233132123313332342312432423133212342121"];
const starts=[148543511,19384481,89834861,74549171,203708201,133257821];
const M=223092870, P=[];
for(let p=2;p<=199;p++)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
for(let i=0;i<6;i++){
  const a=[0];
  for(const h of [...words[i%3]][i<3?"slice":"reverse"]()) a.push(a.at(-1)+Number(h));
  const r=starts[i], mark=new Set(a);
  for(let t=0;t<=188;t++){
    const isMarked=t%2===0&&mark.has(t/2);
    const physicalUnit=P.filter(p=>p<=19).every(p=>(r+t)%p);
    if(isMarked!==physicalUnit)throw [i,t];
  }
  for(const p of P.filter(p=>p<=23))if(a.some(h=>(r+2*h)%p===0))throw [i,p];
  let b=words[i%3].split("").map(Number);
  while(b.length>1)b=b.slice(1).map((x,j)=>Math.abs(x-b[j]));
  const pp=P.filter(p=>p>23);
  const mask=pp.map(p=>Uint8Array.from({length:p},(_,t)=>+a.every(z=>(r+M*t+2*z)%p)));
  let h=1,v=[0];
  for(let j=0;j<5;j++){
    const p=pp[j], next=[];
    for(const s of v) for(let t=s;t<h*p;t+=h) if(mask[j][t%p])next.push(t);
    h*=p;v=next;
  }
  const top=Number((10n**18n-BigInt(r+188))/BigInt(M));
  let counts=[0,0,0];
  for(const s of v)for(let t=s;t<=top;t+=h){
    for(let j=5;j<pp.length&&mask[j][t%pp[j]];j++){
      const k=[53,97,199].indexOf(pp[j]);if(k>=0)counts[k]++;
    }
  }
  console.log(i,r,b[0],v.length,top,counts);
}
```
The quotient arithmetic fits exactly in JavaScript integers; the physical upper cutoff is formed with BigInt. The argument transfers a marked wheel pattern to a literal finite prime-residue obstruction, not to an unconditional prime tuple theorem.
