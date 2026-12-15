# Exactly six replacements escape the 35-lane Pascal island and restore a cubic

At prime 84,047 and mask 40, the [five-swap barrier](https://github.com/eliottcassidy2000/math/blob/07859fae916864f5d6df6dfcae610872a3947014/research/gilbreath_pascal_35_lane_five_swap_barrier_20261215.md) excludes all preserving exits of size at most five. The bank below provides a six-swap exit and fits a Boolean polynomial of degree at most three on its 35 retained addresses. This is a finite statement about a calibrated driver guarantee, not a wall bound.

Use the old bank with the common 31 lanes, choice 43 and triple (424,440,441). Remove 252,253,254,255,506,507; insert 172,428,430,444,445,446. The independent replay checks the two banks' meets and downset parity, then the cubic directly. Each monomial is represented by its subset mask with 40 adjoined (the two fixed bits of the plane).

```js
const C=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,248,249,250,251,252,253,254,255,504,505,506,507,508,509,510,511];
const A=[...C,43,424,440,441], drop=[252,253,254,255,506,507], add=[172,428,430,444,445,446];
const B=A.filter(x=>!drop.includes(x)).concat(add);
const P=[], s=new Uint8Array(110000);
for(let x=2;P.length<8195;x++)if(!s[x]){P.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
if(P[8192]!==84047)throw Error("prime fixture");
function obs(x){let v=0;for(let j=0;j<16;j++)v^=((P[8192-512*j-x]-1)>>1)&1;return v;}
const sub=(a,b)=>(a&b)===a;
for(const Q of [A,B]){
 if(new Set(Q).size!==35 || Q.some(x=>!sub(40,x)||Q.some(y=>!Q.includes(x&y))||(Q.filter(y=>sub(y,x)).length&1)!==obs(x))) throw Error("saturation");
}
const cubic=[40,41,42,43,44,45,46,47,56,57,58,59,60,62,104,105,106,108,109,110,120,122,168,169,170,184,186,232,234,296,297,300,312,360,361];
const pop=x=>x?1+pop(x&(x-1)):0;
if(cubic.some(x=>!sub(40,x)||pop(x^40)>3)||B.some(x=>(cubic.filter(y=>sub(y,x)).length&1)!==obs(x)))throw Error("cubic");
```

The old bank contains the entire original four-dimensional face, including all the removed addresses; the new bank contains ten of its sixteen addresses. The cubic certificate does not say the unprobed prime tape has cubic degree. It certifies that at the exact escape distance a different optimal bank no longer forces any quartic witness for its own readings.
