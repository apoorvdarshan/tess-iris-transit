const plot = document.querySelector('#plot')
const caption = document.querySelector('figcaption')
const buttons = document.querySelectorAll('button')

function draw(data, residual) {
  const compact = plot.clientWidth < 540
  const w = compact ? 460 : 840
  const h = compact ? 340 : 510
  const left = compact ? 56 : 72
  const top = 24, bottom = h - 97
  const min = -1.6, max = residual ? 1.6 : 3
  const x = t => left + (t + 8.2) / 16.4 * (w - left - 14)
  const y = v => top + (max - v) / (max - min) * (bottom - top)
  plot.replaceChildren()
  plot.setAttribute('viewBox', `0 0 ${w} ${h}`)
  plot.setAttribute('aria-label', residual
    ? 'Measured minus predicted loss, averaging −0.088 percentage points in the central interval.'
    : 'Loss before sky subtraction peaks near the catalog center. The measured central average is 1.927%, compared with a raw estimate of 2.015%.')
  function add(tag, attrs, label) {
    const el = document.createElementNS(plot.namespaceURI, tag)
    for (const [key, value] of Object.entries(attrs)) el.setAttribute(key, value)
    if (label) el.textContent = label
    plot.append(el)
    return el
  }
  const font = {'font-size':compact ? 16 : 21, fill:'#10182a'}
  add('rect',{x:x(-1.368),y:top,width:x(1.368)-x(-1.368),height:bottom-top,fill:'#edf2fa'})
  for(let i=-1; i<=max; i++){
    add('line',{x1:left,x2:w-14,y1:y(i),y2:y(i),stroke:i===0?'#647184':'#bdc5ce'})
    add('text',{x:left-10,y:y(i)+6,'text-anchor':'end',...font},`${i}%`)
  }
  add('path',{d:`M${left},${top}V${bottom}H${w-14}`,fill:'none',stroke:'#252b35'})
  for(let i=-8; i<=8; i+=2){
    add('line',{x1:x(i),x2:x(i),y1:bottom,y2:bottom+7,stroke:'#252b35'})
    add('text',{x:x(i),y:bottom+32,'text-anchor':'middle',...font},i>0?`+${i}`:`${i}`)
  }
  add('text',{x:x(0),y:h-22,'text-anchor':'middle',...font},'Hours from catalog center')
  if (!residual) add('polyline',{points:data.map(d=>`${x(d.hours)},${y(d.raw_pct)}`).join(' '),fill:'none',stroke:'#e86e00','stroke-width':2.4,'stroke-linejoin':'round'})
  for(const d of data){
    const v = residual ? d.residual_pct : d.loss_pct
    const dot = add('circle',{cx:x(d.hours),cy:y(v),r:compact?2.8:4,fill:'#101f48'})
    const title = document.createElementNS(plot.namespaceURI, 'title')
    title.textContent = `${d.hours.toFixed(2)} h: ${v.toFixed(3)}%`
    dot.append(title)
  }
  caption.replaceChildren()
  for (const label of residual ? ['Measured minus raw estimate'] : ['Measured','Raw estimate']) {
    const item = document.createElement('span')
    item.textContent = label
    caption.append(item)
  }
}

async function load() {
  const r = await fetch('paper/series.csv')
  if (!r.ok) throw new Error(`Data unavailable: ${r.status}`)
  const [head, ...rows] = (await r.text()).trim().split(/\r?\n/)
  const keys = head.split(',')
  const data = rows.map(row => {
    const fields = row.split(',')
    return Object.fromEntries(['hours','loss_pct','raw_pct','residual_pct'].map(key=>[key,parseFloat(fields[keys.indexOf(key)])]))
  })
  if (data.length !== 97 || data.some(d=>!Object.values(d).every(Number.isFinite))) throw new Error('Incomplete data')
  let residual = false
  plot.removeAttribute('hidden')
  draw(data, residual)
  document.querySelector('#fallback').hidden = true
  document.querySelector('.switch').hidden = false
  buttons.forEach((b,i)=>b.addEventListener('click',()=>{
    residual = i===1
    buttons.forEach(btn=>btn.setAttribute('aria-pressed', String(btn===b)))
    draw(data,residual)
  }))
  window.addEventListener('resize',()=>draw(data,residual))
}

async function visits() {
  if (location.origin !== 'https://tess-iris-transit.apoorvdarshan.com') return
  const key = 'tess-iris-transit:visit'
  const day = new Date().toISOString().slice(0,10)
  let method = 'GET'
  try { if (localStorage.getItem(key) !== day) method = 'POST' } catch { /* read only */ }
  const response = await fetch('https://visits.apoorvdarshan.com/v1/tess-iris-transit',{method,credentials:'omit'})
  if (!response.ok) return
  const {visits} = await response.json()
  if (!Number.isSafeInteger(visits) || visits < 0) return
  document.querySelector('#visits').textContent = `Visits: ${visits.toLocaleString()}`
  if (method==='POST') localStorage.setItem(key,day)
}
load().catch(error=>console.warn('Using the paper figure.',error))
visits().catch(()=>console.warn('Visit counter unavailable.'))
