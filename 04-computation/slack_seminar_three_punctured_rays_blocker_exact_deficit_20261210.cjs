'use strict';
function mul(a,b){let r=0;for(let i=0;i<3;i++){if((b>>i)&1)r^=a;a<<=1;if(a&8)a^=11;}return r;}
const trace=a=>a^mul(a,a)^mul(mul(a,a),mul(a,a));
const V=[];
for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<8;c++)if([a,b,c].find(x=>x)===1)V.push([a,b,c]);
const cm=V.map(([a,b,c])=>{let S=0n;for(let u=1;u<=7;u++)for(let v=1;v<=7;v++)for(let x=1;x<=7;x++){const z=trace(mul(mul(u,a),x))|(trace(mul(mul(v,b),x))<<1)|(trace(mul(c,x))<<2);S|=1n<<BigInt(8*((u-1)*7+v-1)+z);}return S;});
const full=(1n<<392n)-1n;const pop=x=>{let z=0;for(;x;x&=x-1n)z++;return z;};
let min=392,numberAtMin=0,witness,examined=0;
for(let i=0;i<73;i++)for(let j=i+1;j<73;j++)for(let k=j+1;k<73;k++){
 examined++; const missing=pop(full^(cm[i]|cm[j]|cm[k]));
 if(missing<min){min=missing;numberAtMin=0;witness=[V[i],V[j],V[k]];}if(missing===min)numberAtMin++;
}
if(V.length!==73||examined!==62196||min!==4||numberAtMin!==98)throw Error("census");
console.log(JSON.stringify({rays:V.length,examined,minOrbitDeficit:min,minBoxes:7*min,numberAtMin,witness}));

