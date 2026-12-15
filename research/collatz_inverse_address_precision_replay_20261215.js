// Exact inverse Syracuse affine, cylinder, precision, and return checks.
function encode(a){let E=0n,C=0n;for(let j=0;j<a.length;j++){E+=a[j];C=(C<<a[j])+3n**BigInt(j);}return [E,C];}
const mod=(x,m)=>(x%m+m)%m;
let checked=0, compared=0, A=[];
for(let mask=0;mask<625;mask++){let r=mask,a=[];for(let j=0;j<4;j++,r=Math.floor(r/5))a.push(BigInt(1+r%5));
const [E,C]=encode(a);let x=1n;while(mod((x<<E)-C,81n))x+=2n;
const y=((x<<E)-C)/81n; let z=x;for(const s of a){const u=(z<<s)-1n;if(u%3n)throw Error("invalid prefix");z=u/3n;if(z<1n||!(z%2n))throw Error("invalid odd stage");}
if(z!==y)throw Error("endpoint");let c=C,e=E;for(let j=4;j>=2;j--){let v=c-3n**BigInt(j-1),s=0n;while(v%2n===0n){v/=2n;s++;}if(s!==a[j-1])throw Error("decoding");e-=s;c=v;}if(e!==a[0])throw Error("head");
A.push([E,C,x,y]); for(let d=1n;d<=3n;d++){let v=3n**d,p=2n*3n**(3n+d);const u=[a[0]+p,...a.slice(1)];const [EE,CC]=encode(u);if(CC!==C||mod(((x<<EE)-CC)/81n-y,v))throw Error("exponent clock");}
checked++;}
for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)if(A[i][2]===A[j][2]){const [e,,x,y]=A[i],[f,,,z]=A[j];const m=27n,diff=k=>mod(y-z+k*((2n<<e)-(2n<<f)),m);const passes=!diff(0n)&&!diff(1n);const direct=[0n,1n,2n,7n,19n].every(k=>!diff(k));if(passes!==direct)throw Error("two-seed rule");compared++;}
console.log({checked,compared});
