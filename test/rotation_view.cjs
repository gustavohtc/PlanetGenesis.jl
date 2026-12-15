const fs=require('fs'),vm=require('vm'),assert=require('node:assert')
const html=fs.readFileSync(process.argv[2],'utf8')
let rects=0,arrows=0
const noop=()=>{}
const ctx={clearRect:noop,createLinearGradient:()=>({addColorStop:noop}),getImageData:()=>({data:new Uint8ClampedArray(1024)}),
fillRect:(...p)=>{assert(p.every(Number.isFinite));rects++},save:noop,translate:noop,rotate:x=>{assert(Number.isFinite(x));arrows++},
beginPath:noop,moveTo:noop,lineTo:noop,stroke:noop,restore:noop}
const dom={'#t':{},select:{selectedIndex:0},'[type=checkbox]':{checked:true},button:{},output:{},i:{style:{}},'#legend':{},tbody:{}}
const sandbox={document:{querySelector:k=>dom[k],querySelectorAll:k=>k==='canvas'?[{getContext:()=>ctx},{getContext:()=>ctx}]:[{},{}]}}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0]+
';for(let j=0;j<3;j++){sel.selectedIndex=j;for(let i=0;i<frames.length;i++){t.value=i;draw()}};check.checked=false;draw()',sandbox)
assert(rects>0&&arrows>0)
assert(!/NaN|undefined/.test(dom.tbody.innerHTML))
console.log({frames:dom['#t'].max+1,rects,arrows})
