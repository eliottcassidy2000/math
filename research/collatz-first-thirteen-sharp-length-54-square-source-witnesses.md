# Two genuine length-54 square-source words on the marked Collatz corridor

Shannon's [exclusion through length 53](https://github.com/eliottcassidy2000/math/blob/43d6a780f8dc3e0e1bafc4da92cd0e8fcd390210/research/collatz-first-thirteen-square-source-through-53-local-global-length-52.md) is sharp. At step five, **two distinct length-54 inverse words** give infinite families with a fresh smaller odd square source and a named square chord on the depth-64 nondecreasing no-111 corridor. This certifies joins on particular families, not descent for all Collatz seeds.

The first witness has
```
X + Y sqrt(339) = (1298840315 + 68462750 sqrt(339)) (97970 + 5321 sqrt(339))^j
j = 5119160160375828581397213400937 + 10279563944029090291760398073856 t,  t >= 0
q = X / 2^27;  r = Y / 3^15;  x = (32 q^2 - 85) / 113
x mod 2^64 = 4941668740168613883
```

At the common step-five landing \(z=(81x+85)/32\), the chord \(x+z=q^2\). The word starts with E, while the marked forward word reaches step five by an odd move, so the incoming edges differ. With \(h\) odd inverses, the tape has endpoint \((2^{54}z-k)/3^h\). Substitution gives \(Aq^2-Br^2=C\), where \(A=2^{54}, B=113\cdot3^{h-4}\), and \(81C=113k-85A\). Modulo 113 the last identity and the norm imply \(32q^2\equiv85\), so \(x\) is integral. Endpoint integrality forces integrality at every earlier inverse step, since the full numerator reduces to each prefix numerator times a power of two modulo the power of three of that prefix. Positivity then follows step by step. The odd norm and even \(X\) imply odd \(r\). The inequalities \(32B>113A\) and \(113C>85B\) give \(r^2<x\).

Both coordinates come from the **same** integral Pell power. Modular exponentiation at \(2^{85}\) and \(3^{15}\) or \(3^{16}\) verifies both divisions, the original ternary seed mark, and the complete 64-step dyadic corridor. The pinned phase \(x=1019+512\cdot3^{14}v\) has \(v\equiv12\) or \(14\pmod{16}\). All checks transport under the displayed exponent periods; there is no separate existential choice at either prime. The replay verifies the four explicit families without expanding the enormous integers.

```js
const rows=[
  {
    "D": "339",
    "beta": [
      "1298840315",
      "68462750"
    ],
    "U": [
      "97970",
      "5321"
    ],
    "visits": 59,
    "a": "5119160160375828581397213400937",
    "p": "10279563944029090291760398073856",
    "x": "4941668740168613883",
    "word": "1101101101101101011011010110101101101011011011010110110110101101",
    "w": "EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOEOOOOOOOOOOOOOOOOEO",
    "abc": [
      "18014398509481984",
      "69797093780086011",
      "98042945235611725"
    ]
  },
  {
    "D": "339",
    "beta": [
      "3752976418300",
      "203833698615"
    ],
    "U": [
      "97970",
      "5321"
    ],
    "visits": 59,
    "a": "5604792938140139663259441377430",
    "p": "10279563944029090291760398073856",
    "x": "12990231351392722939",
    "word": "1101101101101011010110110110110101101101101101101010110110110101",
    "w": "EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOEOOOOOOOOOOOOOOOOEO",
    "abc": [
      "18014398509481984",
      "69797093780086011",
      "98042945235611725"
    ]
  },
  {
    "D": "113",
    "beta": [
      "22822744986080",
      "2146983247539"
    ],
    "U": [
      "1204353",
      "113296"
    ],
    "visits": 59,
    "a": "11414400259789700015370958216710",
    "p": "11564509437032726578230447833088",
    "x": "16107306073541042171",
    "word": "1101101101101011010110110110101101101011011011010110110101101101",
    "w": "EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOOOOOOOOOOOOOOOOEO",
    "abc": [
      "18014398509481984",
      "209391281340258033",
      "330558242093879527"
    ]
  },
  {
    "D": "113",
    "beta": [
      "8731230768",
      "819582413"
    ],
    "U": [
      "1204353",
      "113296"
    ],
    "visits": 59,
    "a": "6006362874665639194341098709497",
    "p": "11564509437032726578230447833088",
    "x": "6443484543904799739",
    "word": "1101101101011011011010110110101101101101011011011011011001101101",
    "w": "EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOOOOOOOOOOOOOOOOEO",
    "abc": [
      "18014398509481984",
      "209391281340258033",
      "330558242093879527"
    ]
  }
];
function mod(x,m){return (x%m+m)%m;}
function inv(a,b){let m=b,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y]}if(a!==1n)throw Error("inv");return mod(x,m);}
function check(o){
 const D=BigInt(o.D),[a,b]=o.beta.map(BigInt),[u,v]=o.U.map(BigInt),j=BigInt(o.a),P=BigInt(o.p),[A,B,C]=o.abc.map(BigInt),e=D===339n?15n:16n;
 function power(n,m){let g=[u,v],r=[1n,0n],mul=([x,y],[z,w])=>[mod(x*z+D*y*w,m),mod(x*w+y*z,m)];for(;n;n>>=1n,g=mul(g,g))if(n&1n)r=mul(r,g);
 return [mod(a*r[0]+D*b*r[1],m),mod(a*r[1]+b*r[0],m),...r];}
 if(a*a-D*b*b!==C||u*u-D*v*v!==1n||B!==D*3n**(2n*e)||A!==2n**54n)throw Error("norm");
 const m2=2n**85n,m3=3n**e;
 for(const m of [m2,m3])if(String(power(P,m).slice(2))!=="1,0")throw Error("period");
 const [X]=power(j,m2),[X3,Y3]=power(j,m3),p2=2n**27n;
 if(X%p2||Y3||!(X/p2&1n))throw Error("coordinate divisibility");
 const m=2n**64n,x=mod((32n*(X/p2)**2n-85n)*inv(113n,m),m);
 const x3=mod((32n*(X3*inv(p2,m3))**2n-85n)*inv(113n,m3),m3);
 if(x!==BigInt(o.x)||(x3-1019n)%3n**14n)throw Error("seed residues");
 const pin=[12,14].find(i=>(x-1019n-512n*3n**14n*BigInt(i))%8192n===0n);if(pin===undefined)throw Error("pin");
 let y=x,s="",S=1n,F=1n;
 for(let i=0;i<64;i++){if(y&1n){y=(3n*y+1n)/2n;s+="1";S*=3n;}else{y/=2n;s+="0";}F*=2n;if(S<F||s.endsWith("111"))throw Error("corridor");}
 if(s!==o.word||!s.startsWith(pin===12?"1101101101011":"1101101101101")||o.w[0]!=="E"||s[4]!=="1")throw Error("fresh pin");
 let k=0n,h=0n;
 for(const ch of o.w){k=2n*k+(ch==="O"?3n**h:0n);if(ch==="O")h++;}
 if(o.w.length!==54||B!==113n*3n**(h-4n)||81n*C!==113n*k-A*85n)throw Error("tape");
 if(a<=0n||b<=0n||v<=0n||u<=1n||j<4n||a*u**4n<=p2*10n**8n||32n*B<=113n*A||85n*B>=113n*C)throw Error("height");
 return pin;
}
if(String(rows.map(check))!=="14,14,14,12")throw Error("pins");
```

## Mod 13 vetoes a second square chord on the exhibited pin-12 family

Only the fourth displayed family is on pin 12, the pin where a simultaneous 5/13 chord is possible in general. Its step-13 chord is **5 modulo 13**, a nonsquare. The progression's unit stride is the identity mod 13. This excludes the simultaneous chord on this family, not on all possible lifts of the length-54 reverse tapes.

```js
const o=rows[3], p=13n,D=BigInt(o.D),[a,b]=o.beta.map(BigInt);
function unit13(n){let [v,w]=o.U.map(BigInt),x=1n,y=0n;
 for(;n;n>>=1n,[v,w]=[mod(v*v+D*w*w,p),mod(2n*v*w,p)])if(n&1n)[x,y]=[mod(x*v+D*y*w,p),mod(x*w+y*v,p)];
 return [x,y];}
if(String(unit13(BigInt(o.p)))!=="1,0")throw Error("mod-13 period");
const [c,d]=unit13(BigInt(o.a)),q=mod((a*c+D*b*d)*inv(2n**27n,p),p);
const x=mod((32n*q*q-85n)*inv(113n,p),p), chord=mod((27875n*x+44143n)*inv(8192n,p),p);
if(chord!==5n)throw Error("step 13");
```
