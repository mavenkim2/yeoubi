# notes

- delta tracking
sample a distance according to inverse CDF of exponential with majorant. if
u < sigma_t / sigma_maj, scatter, otherwise it's a null scatter and you need to keep 
distance sampling

why is sampling in thin volumes high variance? is it the thin volumes themselves, 
or certain lighting conditions combined with thin volumes? 

to my understanding transmittance sampling/delta tracking is awkward because 
low density volumes tend to sample large step sizes, so you don't sample the inside 
of the volume even if it actually has high contribution


just literally thinking of whatever comes to mind, with no understanding of anything
- what if whenever a ray enters a volume, you update a guiding structure somehow 
with some information
- usually you have octrees or some acceleration structure to store majorants. why 
not store more information there? 

patterns from previous research
- tabulating integrals into luts, then lerping
- some approximation/assumption 
- 

## volume scattering probability guiding
uses resampling version of delta tracking 

essentially you ratio track, store weights of each sample along ray, 
and then choose a sample based on its weight (easy to reformulate as weighted reservoir)

these weights can then be scaled how you want

the proposed weights used for scaling are: 

P1vol = Lv / (Lv + Ls), where Lv is ot * Lis (in scattered) * Tr, Ls is the outgoing surface radiance

or P2vol = sqrt(M1vol) / (sqrt(M1vol) + sqrt(M2vol))

questions: 
- how exactly are the weights calculated?
