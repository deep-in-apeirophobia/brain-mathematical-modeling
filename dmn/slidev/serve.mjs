import { createServer } from 'node:http'
import { readFileSync, createReadStream, existsSync } from 'node:fs'
import { randomBytes } from 'node:crypto'
import { extname } from 'node:path'

const key = process.env.REMOTE_KEY || randomBytes(12).toString('hex')
const notes = Array.from(readFileSync('slides.md', 'utf8').matchAll(/<header>(.*?)<\/header>[^]*?<!--([^]*?)-->/g), m => ({title:m[1], text:m[2].trim()}))
const index = readFileSync('dist/index.html','utf8')
const clients = new Set()
const controls = {
  2: {front:'Front',back:'Back',side:'Side'},
  7: {'net-default':'DMN','net-sensory':'Sensory','net-memory':'Hippocampus','net-attention':'Attention','net-arousal':'Arousal','net-salience':'Salience','net-basal':'Basal forebrain'},
}
let slide = 1
let region = ''
const highlight = res => res.write(`event: region\ndata: ${region}\n\n`)
const send = res => res.write(`data: ${slide}\n\n`)
setInterval(() => clients.forEach(res => res.write(': heartbeat\n\n')), 15000)
const types = {'.js':'text/javascript', '.css':'text/css', '.png':'image/png', '.svg':'image/svg+xml', '.woff2':'font/woff2', '.json':'application/json'}

types['.bin'] = 'application/octet-stream'
createServer((req,res) => {
  const path = req.url.split('?')[0]
  res.setHeader('Cache-Control','no-store')
  res.setHeader('Referrer-Policy','no-referrer')
  if (path === '/ap') {
    if (!existsSync('ap-display.html')) return res.writeHead(404).end('Configure ap-display.html first. See README.md.')
    res.setHeader('Content-Type','text/html; charset=utf-8')
    return res.end(readFileSync('ap-display.html'))
  }
  if (path === '/events') {
    res.writeHead(200, {'Content-Type':'text/event-stream'})
    clients.add(res)
    res.on('close', () => clients.delete(res))
    send(res)
    return highlight(res)
  }
  if (path === '/region' && req.method === 'POST' && req.headers['x-key'] === key) {
    const value=req.headers['x-region']
    if (!controls[slide] || (value!=='clear' && !Object.hasOwn(controls[slide],value))) return res.writeHead(400).end()
    region=value==='clear'?'':value
    clients.forEach(highlight)
    return res.writeHead(204).end()
  }
  if (path === '/move' && req.method === 'POST' && req.headers['x-key'] === key) {
    const target = Number(req.headers['x-slide'])
    if (!Number.isInteger(target) || target < 1 || target > notes.length) return res.writeHead(400).end()
    slide = target
    region = ''
    clients.forEach(highlight)
    clients.forEach(send)
    return res.writeHead(204).end()
  }
  if (path === '/remote/' + key) {
    res.setHeader('Content-Type','text/html; charset=utf-8')
    return res.end(readFileSync('remote.html','utf8').replace('/*CONTROLS*/',JSON.stringify(controls)).replace('/*NOTES*/',JSON.stringify(notes).replaceAll('<','\\u003c')))
  }
  if (path === '/' || path === '/live') {
    res.setHeader('Content-Type','text/html; charset=utf-8')
    return res.end(index.replace('</body>',`<script>
      const live = new EventSource('/events')
      live.onmessage = e => location.hash = '/' + e.data
      live.addEventListener('region',e=>{
        document.documentElement.dataset.dmn=e.data
        window.dispatchEvent(new CustomEvent('dmn-region',{detail:e.data}))
      })
    </script></body>`))
  }
  if (path === '/deck') return res.writeHead(200,{'Content-Type':'text/html; charset=utf-8'}).end(index)
  if (path === '/favicon.ico') return res.writeHead(204).end()
  if (['/figures/artifact/01_dmn_architecture.png','/figures/drawn/02_dmn_interactions.png'].includes(path)) {
    return res.writeHead(200,{'Content-Type':'image/png'}).end(readFileSync('..'+path))
  }
  if (!/^\/assets\/(?:[\w-]+\/)*[\w.-]+$/.test(path) || !types[extname(path)]) return res.writeHead(404).end()
  res.setHeader('Content-Type',types[extname(path)])
  createReadStream('dist'+path).on('error',()=>res.writeHead(404).end()).pipe(res)
}).listen(3030, process.env.HOST || '127.0.0.1', () => console.log(`Display: /   Remote: /remote/${key}`))
