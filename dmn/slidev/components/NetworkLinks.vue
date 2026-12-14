<template>
  <div class="links-map">
    <svg viewBox="0 0 850 332" aria-hidden="true">
      <g v-for="(net,i) in networks" :key="net.id" :data-region="net.id" :color="i<4?'#08746b':'#a34326'">
        <path :d="net.path" fill="none" stroke="transparent" stroke-width="24"/>
        <path class="wire" :d="net.path" fill="none" stroke="currentColor" stroke-width="2.5"/>
        <circle :cx="i%2?596:254" :cy="48+118*Math.floor(i/2)" r="5" fill="currentColor"/>
      </g>
      <circle cx="425" cy="166" r="140" fill="#e2eee8"/>
      <circle cx="425" cy="166" r="132" fill="#102d3d"/>
    </svg>
    <div class="atlas-tissue" data-region="net-default" :data-license="license">
      <canvas class="network-3d" width="480" height="368" :data-mesh="mesh" aria-label="Rotating bilateral brain with selected regions in gold" />
      <img :src="atlas" alt="Left cerebral hemisphere, with the selected anatomical structure in gold" />
    </div>
    <div class="hub">DMN</div>
    <div v-for="(net,i) in networks" :key="net.id" class="site-name" :data-region="net.id">{{ labels[i] }}</div>
    <div v-for="net in networks" :key="net.id" class="branch" :data-region="net.id"><strong>{{ net.name }}</strong>{{ net.detail }}</div>
  </div>
</template>
<script setup>
import '../regions.js'
import '../network-view.js'
import mesh from '../networks.gz?url&inline'
import license from '../CBIG-license.md?raw'
const labels=['Visual + somatomotor','Both hippocampi','Dorsal attention','Brainstem inset →','Salience + ventral attention','Both sides']
import atlas from '../atlas.webp?inline'
const networks = [
  {id:'net-sensory',name:'Sensory cortex',site:'Postcentral gyrus',detail:'Models suggest signals travel both ways.',path:'M254 48 H291 Q313 48 351 104'},
  {id:'net-memory',name:'Hippocampus',site:'Hippocampus',detail:'DMN activity rises during bursts of memory replay.',path:'M596 48 H559 Q537 48 499 104'},
  {id:'net-attention',name:'Attention network',site:'Superior parietal lobule',detail:'Its activity often rises as DMN activity falls.',path:'M254 166 H329'},
  {id:'net-arousal',name:'Arousal network',site:'Thalamus',detail:'Nerve fibers link wakefulness centers to the DMN.',path:'M596 166 H521'},
  {id:'net-salience',name:'Salience network',site:'Anterior insula',detail:'Stimulating the insula reduced DMN activity in rats.',path:'M254 284 H291 Q313 284 351 228'},
  {id:'net-basal',name:'Basal forebrain',site:'Basal forebrain',detail:'Stimulating specific cells raised DMN activity in rodents.',path:'M596 284 H559 Q537 284 499 228'},
]
</script>
