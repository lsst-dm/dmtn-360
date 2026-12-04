# The New MultiBandDetectionTask

```{abstract}
Currently detection on coadds is performed running `DetectCoaddSourcesTask`, which runs `DynamicDetectionTask` on each band and then `MergeDetectionsTask` to merge the catalogs into a single catalog. `MultiBandDetectionTask` is a single pipeline task that replaces those calls by running `MultiResolutionDetectionTask` on all bands simultaneously, creating a more complete and pure catalog. This technote describes these new tasks and offers a comparison with the legacy `DynamicDetectionTask` results. It also lists the shortcomings of the new detection task and how they will be addressed in the future.
```

## Introduction

### Why a new detection task

The Rubin Observatory LSST science pipelines currently have two different detection tasks that live in the `meas_algorithms` package: `SourceDetectionTask`, which is the base detection task that runs primarily on single visit images, and `DynamicDetectionTask`, which runs on coadds. `DynamicDetectionTask` traces its history back to the era when the science pipelines were being used to process data from the Hyper Suprime-Cam (HSC) camera on the Subaru telescope. Researchers on the HSC project noticed that many faint sources were not passing the detection cuts, resulting in several "hacks" being created in order to better detect sources when bright stars and galaxies are important. The TL;DR is that `DynamicDetectionTask` adds code to rescale the variance and subtracts a local background in order to create a more complete overall catalog. As LSST has begun to process a much wider variety of fields it has become apparent that the hacks in `DynamicDetectionTask` are fragile at LSST scales, missing obvious detections in deep fields, creating multiple spurious detections in noisier fields, and missing a great number of detections in crowded fields.

### How the new tasks are different

Similar to the current scheme, there is a pipeline task, `MultiBandDetectionTask`, that calls a descendant of `SourceDetectionTask` called `MultiResolutionDetectionTask`. As described in {ref}`detection-with-starlets`, `MultiResolutionDetectionTask` uses starlets, a particular undecimated wavelet that has been proven useful in processing astrophysical images {cite:p}`2007ITIP...16..297S,2006aida.book.....S`, which in the case of detection work as compensated filters. This allows them to essentially do a local background subtraction for free and results in detection catalogs that are more complete with fewer spurious sources (therefore higher purity).

## The algorithms involved

### Building the Detection Image

Currently detection in the science pipelines runs on the so-called "matched filter" image, the optimal detection statistic for a single point source in a background subtracted image with Gaussian noise centered at zero. This result appears in multiple papers including {cite:t}`1999AJ....117...68S`, {cite:t}`Kaiser04` and {cite:t}`2017ApJ...836..187Z`, which all include the same assumptions:
- There is only a single source in the image (or at least within the reach of the PSF)
- That source is a point source
- The background is known and has been perfectly subtracted
- Sources may have either positive or negative flux (implicit in the $\chi^2$ coadd of {cite:t}`1999AJ....117...68S`, which treats positive and negative deviations identically).

We know that none of these assumptions are true, so in this section we derive the maximum-likelihood (GLRT) detection statistic under relaxed versions of these assumptions. It is recommended that one reads sections 1-3 of {cite:t}`2017ApJ...836..187Z` before continuing, as we will use their notation and assume knowledge of their method. We will also borrow their liberal use of expressions where sometimes they are written as images with convolutions (using the $\otimes$ symbol), sometimes as vectorized matrices, and sometimes as two indexed image arrays, in the form that most closely matches our expressions to the ones obtained in {cite:t}`2017ApJ...836..187Z`.

#### Brief Background

We will first give a quick review of Section 2.1 in {cite:t}`2017ApJ...836..187Z`, where they outline the basic statistics needed to build the detection image. Then we'll fill in a couple of gaps left unsaid in their paper which will be needed later on in this work. They first define the set of independent Gaussian variables $X_j$ with variance

$$
V[X_j] = \sigma_j^2
$$

and calculate the expected value for the hypotheses $\mathcal{H}_0$ and $\mathcal{H}_1$, the null and signal hypotheses respectively, as

$$
\begin{aligned}
E[X_j|\mathcal{H}_0] &= 0 \\
E[X_j|\mathcal{H}_1] &= \mu_j T
\end{aligned}
$$(eq:expected-simple)

where $\mu_j$ are scaling factors for each observation. Since the noise is Gaussian we can write the log-likelihood for a given hypothesis as

$$
\mathcal{L}[X| \mathcal{H}_\alpha] = C-\sum_j \frac{(X_j-E[X_j|\mathcal{H}_\alpha])^2}{2\sigma_j^2}
$$

and use the {cite:t}`1933RSPTA.231..289N` log-likelihood ratio test statistic

$$
\begin{aligned}
\mathcal{L} = \ln\frac{p(X|\mathcal{H}_1)}{p(X|\mathcal{H}_0)} &= \mathcal{L}[X|\mathcal{H}_1]-\mathcal{L}[X|\mathcal{H}_0] \\
&=\sum_j \frac{X_j^2}{2\sigma_j^2} - \sum_j \frac{(X_j-\mu_jT)^2}{2\sigma_j^2} \\
&= \sum_j \frac{2X_j\mu_jT - \mu_j^2T^2}{2\sigma_j^2} \\
&\simeq \sum_j \frac{\mu_j T}{\sigma_j^2} X_j,
\end{aligned}
$$(eq:log-statistic)
where they threw away the $T^2$ term because it is independent of the data. They then note that the log-likelihood is linear in $T$ and define the statistic

$$
S=\sum_j \frac{\mu_j}{\sigma_j^2} X_j.
$$(eq:S-defined)

It will be useful for our purposes to expand a bit on this section, as they never define the expected value $S$ given $\mathcal{H}_1$ and we will require it to extend the detection statistic. The general expected value is

$$
\begin{aligned}
E[S|\mathcal{H}_\alpha] &= E\left[\sum_j \frac{\mu_j}{\sigma_j^2} X_j|\mathcal{H}_\alpha \right] \\
 &= \sum_j \frac{\mu_j}{\sigma_j^2} E[X_j|\mathcal{H}_\alpha].
\end{aligned}
$$

Plugging in [](#eq:expected-simple) gives

$$
\begin{aligned}
E[S|\mathcal{H}_0] &= 0 \\
E[S|\mathcal{H}_1] &= \sum_j \frac{\mu_j^2}{\sigma_j^2}T
\end{aligned}
$$

Similarly the variance is given by

$$
\begin{aligned}
V[S|\mathcal{H}_\alpha] &= V \left[ \sum_j \frac{\mu_j}{\sigma_j^2} X_j|\mathcal{H}_\alpha \right] \\
V[S|\mathcal{H}_\alpha] &= \sum_j \frac{\mu_j^2}{\sigma_j^4} V[X_j|\mathcal{H}_\alpha] \\
V[S] &= \sum_j \frac{\mu_j^2}{\sigma_j^2} \equiv I,
\end{aligned}
$$(eq:variance-I)

which allows us to write the expected value as

$$
E[S|\mathcal{H}_1] = IT.
$$(eq:expected-I)

(extended-sources)=
#### Extended Sources

For their model, {cite:t}`2017ApJ...836..187Z` assume that they have images with per-image variance $\sigma_j^2=V[\epsilon_j]$ and a single point source at the origin, so that $T=T_0\delta_{(0,0)}$, where $T_0$ is the object's flux and $\delta_{(0,0)}$ is 1 at $(0, 0)$ and 0 everywhere else, and $F_j$ is the flux-based photometric zero-point (transparency $\times$ effective area $\times$ detector sensitivity). This gives them the model

$$
\begin{aligned}
M_j &= F_jT_0(\delta_{(0,0)}\otimes P_j)+\epsilon_j \\
M_j &= F_jT_0P_j+\epsilon_j
\end{aligned}
$$(eq:zackay-mj)

Plugging $\mu_j=F_j P_j$ and $T=T_0$ into [](#eq:expected-I) and [](#eq:S-defined) gives them

$$
E[S|\mathcal{H}_1] = IT_0
$$

and

$$
S = \sum_j \frac{F_j \overleftarrow{P_j} \otimes M_j}{\sigma_j^2},
$$(eq:zackay-S)

where $\overleftarrow{P_j}(x)=P_j(-x)$ is the reversed PSF, so that convolving with it is the same as correlating with $P_j$.


For extended sources we can generalize the true sky image to

$$
T(x) = T_0 G(x),
$$

where $G$ is a normalized extended (galaxy) profile that sums to unity. We note that $G$ specifies a single profile and that for true optimal detection of extended sources we would need a family of profiles that sufficiently represents the extended sources (i.e. low surface brightness galaxies) in separate coadds, where detection is run on each of them. In practice the matched filter statistic is sufficient for most galaxies and it's only in the low SNR regions where adding a few additional (Sersic?) profiles might improve detection at the margins. To see how this changes our overall detection statistic $S$ we update [](#eq:zackay-mj) to be the observation

$$
M_j = F_jT_0(G\otimes P_j)+\epsilon_j
$$

which still has variance

$$
V[\epsilon_j] = \sigma_j^2.
$$

For convenience we will write the observation with template $G$ as

$$
M_j = F_jT_0\tilde{P_j}+\epsilon_j
$$(eq:extended-model)

where we define $\tilde{P_j}=G\otimes P_j$ as the kernel used for convolutions. Carrying through the rest of Zackay's calculations we arrive at

$$
\mu_{j,x}=F_j\tilde{P_j}(x)
$$

for the scaling factor $\mu_j$ and

$$
S=\sum_j{\frac{F_j}{\sigma_j^2}\overleftarrow{\tilde{P_j}}\otimes M_j}
$$
which is essentially [](#eq:zackay-S) with the new kernel $\tilde{P_j}$ replacing the bare PSF $P_j$.

(multi-band-detection-image)=
#### Multi-band Detection Image

Unlike {cite:t}`1999AJ....117...68S`, Zackay does not extend the detection algorithm to multiband images *with unknown flux*. While this is described in {cite:t}`1999AJ....117...68S`, it's worth continuing here with Zackay's notation in order to use this later on and justify why we use a $\chi^2$ coadd as opposed to a Kaiser (linear) coadd. We can use the same sum over $j$ for independent observations

$$
M_j = F_jT_b\tilde{P_j}+\epsilon_j
$$(eq:observation-multiband)

for a source at the origin with flux $T_b$ in band $b$ (as in Zackay eq 24). Shifting to position $p$ as in Zackay eq 26 gives the detection statistic

$$
S_b(p) = \sum_{j\in b, x}\frac{F_j \tilde{P_j}(x)}{\sigma_j^2}M_j(x-p),
$$(eq:band-statistic)

where here we are only summing over the subset of $j$ in band $b$ and use of $\tilde{P_j}$ for a general template.

The $I$ statistic from [](#eq:variance-I) becomes
$$
I_b=V[S_b|\mathcal{H}_0]=\sum_{j\in b,x} \frac{F_j^2\tilde{P_j}(x)^2}{\sigma_j^2}
$$

and the expectation and variance are given by

$$
\begin{aligned}
E[S_b] &= T_b I_b \\
V[S_b] &= I_b.
\end{aligned}
$$

Next we define

$$
\begin{aligned}
\omega_b &\equiv \frac{S_b}{\sqrt{I_b}} \\
a_b &\equiv E[\omega_b] = \frac{E[S_b]}{\sqrt{I_b}} = T_b\sqrt{I_b} \\
V[\omega_b] &= 1,
\end{aligned}
$$(eq:band-params)

where  $\omega_b$ is just the normalized $S_\sigma=S/\sigma_S$ in equation 29 from {cite:t}`2017ApJ...836..187Z`. The Neyman Pearson log-likelihood test then gives

$$
\begin{aligned}
\mathcal{L}(a) &= \ln\frac{p(M | \mathcal{H}_1(a))}{p(M | \mathcal{H}_0)} \\
&= \sum_b \left( \frac{\omega_b^2}{2} - \frac{(\omega_b-a_b)^2}{2} \right) \\
&= \sum_b \left( a_b \omega_b - \frac{a_b^2}{2} \right)
\end{aligned}
$$(eq:logL-unknown)

where $M$ is the random variable made up of the $M_j$ observations, $\mathcal{H}_0$ is the null detection hypothesis, and $\mathcal{H}_1$ is the hypothesis that the model contains a source centered at a given pixel location.

When the flux ratios are known, i.e. $T_b=Tf_b$ with known $f_b$, then

$$
\begin{aligned}
a_b \omega_b &= T f_b S_b \\
\mathcal{L} &= T \sum_b f_b S_b-\frac{1}{2} T^2 \sum_b f_b^2 I_b,
\end{aligned}
$$

which gives the same detection image result as [](#eq:band-statistic), with $F_j\rightarrow F_j f_b$. In other words, *with a known flux the optimal statistic is still a linear combination of the matched filter images*.

When the flux is not known, the Neyman-Pearson lemma no longer applies, because the signal hypothesis has a separate unknown amplitude in every band. Instead we use a generalized likelihood ratio test (GLRT), maximizing [](#eq:logL-unknown) over the unknown amplitudes:

$$
\frac{\partial \mathcal{L}}{\partial a_b} = \omega_b-a_b = 0,
$$

which gives a maximum at $a_b=\omega_b$. Substituting back into [](#eq:logL-unknown) we get

$$
\begin{aligned}
\mathcal{L}_\textrm{max} &= \sum_b \left( \omega_b^2 - \frac{\omega_b^2}{2} \right) \\
&= \frac{1}{2}\sum_b \omega_b^2 \\
&= \frac{1}{2}\sum_b \frac{S_b^2}{I_b},
\end{aligned}
$$(eq:chi2)

the $\chi^2$ coadd as defined in {cite:t}`1999AJ....117...68S`.

#### Assuming Non-Negative Flux

In addition to losing the linearity of the measurements, another disadvantage of the $\chi^2$ coadd is that we also lose the sign of each pixel, which inevitably pollutes our detection catalog. Fortunately there is a mathematically sound method to prevent those spurious detections. Returning to the likelihood ratio in [](#eq:logL-unknown), we constrain our solution using $a_b\geq0$. Since $\mathcal{L}$ is a downward parabola with a maximum at $a_b=\omega_b$, we see that
- If $\omega_b \geq 0$: the peak is in the allowed region and contributes $1/2$ $\omega_b^2$, as before
- If $\omega_b \lt 0$: the peak is outside of the allowed region and the parabola is decreasing for all $a_b \geq 0$, so the best allowed value is $a_b=0$, contributing nothing.

For this reason we define a new detection statistic

$$
\begin{aligned}
D \equiv 2\mathcal{L}_\textrm{max} &= \sum_{b=1}^B \omega_b^2, \\
D \equiv 2\mathcal{L}_\textrm{max} &= \sum_b \frac{S_b^2}{I_b}, \\
D_+ \equiv 2\mathcal{L}_\textrm{max}|_{a_b\geq0} &= \sum_{b=1}^B \textrm{max}(\omega_b, 0)^2 \\
D_+ \equiv 2\mathcal{L}_\textrm{max}|_{a_b\geq0} &= \sum_b \frac{\textrm{max}(S_b, 0)^2}{I_b},
\end{aligned}
$$

where $B$ is the total number of bands and $D_+$ is the likelihood ratio with the amplitudes constrained to $a_b\geq0$.

To account for this statistically we have to consider its effect on $\mathcal{H}_0$, the pixels with no signal in them. Given that $\omega_b$ is Gaussian, it will be positive with probability 1/2 in any given band, independent of the others. This means that we have $k$ bands that "survive" the clipping. In {ref}`Appendix A <appendix-a>` we calculate the probability that a pure-noise pixel has $D_+$ greater than a given value $d$, where $B$ is the number of bands with coverage at that pixel:

$$
\begin{aligned}
P(D_+>d|\mathcal{H}_0) &= \sum_{k=1}^B 2^{-B} \binom{B}{k} P\left(\chi_k^2 >d \right) \\
P(D_+>d|\mathcal{H}_0) &= \sum_{k=1}^B 2^{-B}\binom{B}{k} \frac{\Gamma \left( \frac{k}{2}, \frac{d}{2} \right)}{\Gamma \left( \frac{k}{2} \right)}.
\end{aligned}
$$

$D_+$ as defined is a perfectly valid detection image, however, in order to interpret that significance we want to transform it into units of $\sigma$.

To make the conversion, we define $\Phi(z)$ as the cumulative distribution of a unit Gaussian, where $1-\Phi(z)$ is the one-sided upper tail. We can equate the null hypothesis from our $\chi^2$ distribution to Gaussian $\sigma$ by equating the probability of a pure noise pixel at point $p$ in $D_+(p)$ to the probability of a unit Gaussian with the same probability using

$$
  P(D_+ > D_+(p)|\mathcal{H}_0) = 1-\Phi(\nu).
$$

Solving for $\nu(p)$, the significance of the detection in $\sigma$, we get

$$
\nu(p) = \Phi^{-1}(1-P(D_+ > D_+(p)|\mathcal{H}_0))
$$

Thus $\nu$ is the normalized significance image that we build for detection, on par with the significance in each band individually.

(backgrounds-and-neighbors)=
#### Including Backgrounds and Neighbors

##### Using Compensated Filters for Backgrounds

Using the results from {ref}`Appendix C <appendix-c>` and treating the background as a nuisance parameter, we define

$$
\mu_j(x, y) \equiv F_j \tilde{P_j}(x-x_0, y-y_0)
$$

with orthogonal component

$$
\begin{align}
\mu_{j\perp}(x,y) &= \mu_j(x,y) - \frac{\left<n_j, \mu_j \right>}{\left< n_j, n_j \right>}n_j(x,y) \\
\mu_{j\perp}(x,y) &= \mu_j(x,y) - \frac{\sum_{x',y'} n_j(x',y') \mu_j(x',y')}{\sum_{x',y'} n_j(x',y')^2} n_j(x,y).
\end{align}
$$

For a flat, unknown background level, $n_j(x,y) = 1$ on a window of $N$ pixels centered on the source. In this case

$$
\begin{align}
\sum_{x,y}n_j(x,y)^2 &= N \\
\sum_{x,y}n_j(x,y)\mu_j(x,y) &= \sum_{x,y} \mu_j(x,y)
\end{align}
$$

giving

$$
\begin{align}
\mu_{j\perp}(x,y) &= \mu_j(x,y) - \frac{\sum_{x',y'} \mu_j(x', y')}{N} \\
&= \mu_j(x,y) - \overline{\mu_j}
\end{align}
$$

where $\overline{\mu_j}$ is the average of $\mu_j$ over the window. Notice that this is just the definition of a zero-sum compensated filter. In {ref}`detection-with-starlets` we show how to use starlets as a compensated filter, which achieves superior results to detection using a matched filter (the current detection algorithm in `SourceDetectionTask`).

##### Narrowing the PSF to account for Neighbors

This section will be made more rigorous at some point but we can use a simple example of detecting a point source with a Gaussian PSF and another point source a distance $d$ away from it, with the results of {ref}`Appendix C <appendix-c>`, to intuitively understand how blending affects the kernel. For a neighboring point source at a known offset $d$ and a Gaussian PSF with standard deviation $s$

$$
\begin{align}
\cos\theta_j &= \frac{\left<n_j,\mu_j\right>}{|n_j||\mu_j|} \\
&= \frac{\sum_{x} P(x)P(x-d)}{\sum_x P(x)^2},
\end{align}
$$(eq:gaussian-neighbor)

where the $F_j$ factors and the PSF normalization cancel in the ratio. For a Gaussian PSF

$$
P(x) \propto e^{-x^2/2s^2}
$$

so the exponent in the numerator of [](#eq:gaussian-neighbor) is

$$
\begin{align}
-\frac{x^2 + (x-d)^2}{2s^2} &= -\frac{(x-d/2)^2}{s^2}-\frac{d^2}{4s^2}.
\end{align}
$$

Plugging this into [](#eq:gaussian-neighbor) gives

$$
\begin{align}
\cos\theta_j &= \frac{e^{-d^2/4s^2} \sum_x e^{-(x-d/2)^2/s^2}}{\sum_x e^{-x^2/s^2}} \\
&= e^{-d^2/4s^2},
\end{align}
$$

since the sum in the numerator is just a shifted version of the sum in the denominator. This gives us

$$
\begin{align}
\mu_{j\perp}(x) \propto P(x)-e^{-d^2/4s^2} P(x-d)
\end{align}
$$

with a retained fractions of the squared S/N

$$
\begin{aligned}
\frac{(\textrm{S/N})^2}{(\textrm{S/N})^2_\textrm{no nuisance}} &= 1-e^{-d^2/2s^2}
\end{aligned}
$$

Subtracting the shifted copy effectively narrows the kernel of the object of interest on the side of the neighbor. Averaging over positions for a neighbor with an unknown angle and distance from the object of interest can be thought of as effectively narrowing the detection kernel. This can be shown more rigorously but a full proof was determined to be outside of the scope of the current draft of this document.

(detection-with-starlets)=
### Detection with starlets

Detection uses starlets created using the à trous method of {cite:t}`2007ITIP...16..297S,2006aida.book.....S`. These were first included in the original scarlet {cite:p}`2018A&C....24..129M` in 2018 by Remy Joseph and were made more efficient in the transition to `scarlet_lite`, so much of the code that this PR is built from has been in `scarlet_lite` since its inception. A complete description of the à trous method is beyond the scope of this technote and the reader is referred to the Starck citations above for a full description of the method.

What makes starlets particularly useful is that they are a form of compensated filter, meaning the wavelet kernel integrates to zero, so they act as a band pass filter. Compensated filters have been shown to be useful for source detection in astrophysical images {cite:p}`1997ApJ...483..350D,2002ApJS..138..185F` although use of them has decreased, as {cite:p}`2017ApJ...836..187Z,2017ApJ...836..188Z` showed that filtering by the PSF is a more optimal detection statistic for *isolated stars* under certain background conditions. We also show in {ref}`backgrounds-and-neighbors` that compensated filters are useful for removing low frequency backgrounds while remaining mathematically consistent with our optimal detection statistic. We have also found through experimentation that with blending, galaxies, and the wide variety of backgrounds faced by LSST, detection with starlets improves our ability to be more background agnostic and importantly more sensitive to blended sources that detection misses when performed directly on PSF filtered coadds. An added side effect that we'll see later is a useful heuristic for associating some detections from shredded galaxies with a single structure (host galaxy), which helps remove spurious sources from the detection catalog.

Starlets work particularly well for detection because of two key features: the à trous method is fast and efficient and the starlet basis is actually a collection of compensated filters at different scales, allowing us to probe different features of galaxies. This multi-resolution (or multi-scale) detection enables us to find fainter low surface brightness (LSB) galaxies that the higher wavelet scales miss. At the time of this technote the final results are still being analyzed and it isn't yet clear if detecting these LSBs is worth the potential spurious sources they seem to be sensitive to. In the end we may end up using only a single wavelet scale.

#### Preparing images for detection

In order to have catalogs that can be merged properly we need to know the significance of each detection on a given *plane* (where a plane is defined as a unique `(band, scale)` combination). This involves taking the starlet coefficients at each scale and weighting them by the proper variance. Like `SourceDetectionTask`, users can choose between `pixel_stdev` and `stdev`, with the former being the default and recommended value just as in `SourceDetectionTask` and `DynamicDetectionTask`. However, in order to correctly calculate the standard deviation we need to properly weight the variance by the wavelet kernel at the appropriate scale. Once each band has been properly weighted into a significance map, we combine the significance map from all of the bands at the same scale into a χ²-like coadd by clipping them at zero and summing them together. This is slightly different from a χ² coadd in that it is convolved with the starlet kernel instead of the PSF and because we clip at zero. However, to simplify the language of this document we will still refer to this as a χ² coadd. The clip at zero has been shown to reduce outliers, as the χ² image is non-negative and large negative noise variations can occasionally have sufficient significance to register as detections. This does complicate the stated significance of the χ² coadd and the code goes through a procedure that is the equivalent of matching the image to the chi-bar squared mixture of χ² distributions derived in {ref}`Appendix A <appendix-a>` and measuring the significance of each pixel in relation to that mixture; however, it is done in log space in order to account for the wide range of magnitudes of flux in an image that otherwise saturates the scipy methods that make the same measurements.

(detecting-on-significance-maps)=
#### Detecting on significance maps

Once the significance maps are built, a watershed method (similar to SExtractor; {cite:alp}`1996A&AS..117..393B`) is used to create footprints and peaks on each plane. A κ parameter is used to ensure that a sufficient saddle exists between two peak detections in order for them to be considered unique. Once peaks are detected on the same plane they are guaranteed to remain distinct and not merged by the merging algorithm. The result is a catalog of `candidates` that contains a row for each peak detection on each plane.

(merging-detections)=
### Merging detections

While χ² coadds {cite:p}`1999AJ....117...68S` have been shown to be optimal for detecting isolated point sources, blending in particular makes it useful to detect across multiple bands. In 2022 the science pipelines created a task to create χ² coadds and while it was an improvement over the `DynamicDetectionTask` results, it would often miss nearby sources that were blended together into a single detection on the χ² coadd. Detecting on separate bands and then merging the results found a lot of visibly obvious blended sources that were easy to spot by eye that the χ² coadd missed. The new detection solves this by detecting in each `ugrizy` band *and* on the χ² coadd. For now it also detects at two different wavelet scales for a total of 14 detection images for each coadd, resulting in the need for a more complicated procedure for merging detections across bands.

First we'll look at the current procedure in `MergeDetectionsTask`:
1. Rank the bands in priority order and iterate through the bands in order from highest to lowest priority.
2. Check to see if a footprint overlaps with any other footprint in the catalog (which it will not for the highest priority band).
3. For new footprints it adds the footprint and its peaks to the catalog.
4. For overlapping footprints:
  - The new footprint is the union of the existing footprint and the footprint for the band. This may result in merging of existing footprints.
  - It finds the nearest peak in the existing footprint to the peak in the incoming footprint. Any peaks closer than `0.3"` to another peak are dropped but the `merge_peak_<band>` flag is set to indicate that the peak was merged from another band. Peaks further than `1.0"` are added as new peaks to the existing footprint and any peaks between `0.3"` and `1.0"` are dropped without setting the `merge_peak_<band>` flag.
5. Sky sources are injected at locations that do not overlap with any existing footprints.
6. Peaks are culled based on a set of criteria to remove junk around big blends.

There are a few flaws in the above algorithm:
- The band priority rank does not take flux into account. This means that the position used from the highest priority band might have very low flux as opposed to another band that the source might be brighter in and thus have a more accurate position.
- A result of the above is that sometimes a peak will be culled because it was below the threshold in the highest priority band even though in another band it might have been bright enough to be considered.
- Nearby peaks in a single band might be merged into a single detection if there is no saddle between them. If that happens in a higher priority band, lower priority bands that detect them as individual peaks can sometimes incorrectly merge the individual detections into a single peak.

The new MultiResolutionDetectionTask merging algorithm works differently. The basic outline (to be explained below) is
1. The candidates are squashed into a position catalog.
2. An adjacency graph is built with edges between positions that are within a search radius.
3. The adjacency graph is subdivided into cliques, where each clique is a single detected peak.
4. The unambiguous candidates are used to set the center of each peak using their median position.

#### Squashing candidates into positions

With detections made across 14 different planes and detection locations differing by at most a few pixels, candidates in different bands often end up with the same integer positions. To simplify the complexity of merging we first combine candidate peaks with the exact same `x` and `y` positions into a single positions catalog that uses bitmasks to track the band and wavelet scale for all candidates that were squashed together. For testing both the candidate and position catalogs are individual data products that we expect to be dropped before DR1 processing begins.

#### Building the adjacency graph

A search radius is created based on the maximum PSF FWHM across the bands and a graph is made that connects all pairs of objects that are within the search radius of each other. The exception is that neighboring peaks detected in the same plane, even within the search radius, are considered to be separate detections and do not have an edge in the adjacency graph. Each connected sub-graph is called a component in the code. This is the same setup as a friends-of-friends algorithm, where individual components would be considered a single peak detection using that algorithm. This method differs in that friends-of-friends will merge two distinct peaks if one plane detected them as a single object and their midpoint is less than the detection radius away from each other. Instead, we treat the lack of an edge in the adjacency graph to be evidence of distinct peaks, meaning that a peak in this scheme is a collection of positions that are all connected to each other by the graph, which in graph theory is called a clique. Determining the minimum number of cliques in a component is then the same as determining the distinct peaks created by a collection of nearby candidates.

#### From components to cliques

In theory this is an NP-hard problem but due to the low numbers of positions for each peak in the final catalog (clique) we can in practice solve this exactly in all but the most crowded fields. In those pathological cases a greedy algorithm is sufficient to find the exact solution nearly all of the time. The full merging procedure typically runs in μs and at most just under 500ms for the most crowded field that LSST was able to build coadds for in DP2.

#### Setting peak locations

In order to turn each clique into a peak we classify each position as an ambiguous or unambiguous detection. Ambiguous positions are ones that connect to all members of more than one clique. For example, midpoint detections can often be associated with the two peaks that were combined into a single detection in bands with a wider PSF and/or wavelet scale. For very nearby sources the majority of the detections can actually be midpoint detections so it's important to remove ambiguous detections first. Unless all of the members of a clique are ambiguous (which is rare but does happen, in which case all candidates are used), the median separable `x` and `y` of the unambiguous candidates is used to set the approximate center of the peak, and the candidate detection nearest to that location is chosen as the location for the peak.


#### Results

To illustrate how this works we've selected a few example sources that were detected as a single peak in the legacy catalog but appear as multiple peaks using the new detection algorithm. In each plot, the panels are as follows:
1. Shows the candidates, with higher frequency scale candidates as circles and lower frequency detections as squares.
2. Shows the positions.
3. Shows the cliques. Each clique (peak) is a different color, and points with a ring around them indicate ambiguous positions that are within the search radius of all of the members of multiple cliques.
4. Shows the detected peaks, marking the sole legacy peak with an x and the new peaks created from cliques with circles.

```{figure} images/example_p25_c4867.png
:name: fig-example-p25-c4867
:alt: Merging steps for patch 25, component 4867
:width: 100%
```

```{figure} images/example_p35_c5556.png
:name: fig-example-p35-c5556
:alt: Merging steps for patch 35, component 5556
:width: 100%
```

```{figure} images/example_p35_c10010.png
:name: fig-example-p35-c10010
:alt: Merging steps for patch 35, component 10010
:width: 100%
```

```{figure} images/example_p43_c14420.png
:name: fig-example-p43-c14420
:alt: Merging steps for patch 43, component 14420
:width: 100%
```

```{figure} images/example_p80_c1941.png
:name: fig-example-p80-c1941
:alt: Merging steps for patch 80, component 1941
:width: 100%
```

```{figure} images/example_p95_c5964.png
:name: fig-example-p95-c5964
:alt: Merging steps for patch 95, component 5964
:width: 100%
```


### Associating shredded galaxies

One of the side effects of better detection of blended sources is that we now have a lot more galaxy sub-populations, for example star-forming regions and spiral arms. In terms of deblending this is desirable: missing features with spectra that differ from the monotonic template created for a galaxy bulge results in poor deblending. In the long term we hope to train a neural network (NN) classifier to identify sub-regions of a shredded galaxy that should be associated with a single structure as opposed to individual sources. In the meantime it was decided to implement a heuristic that identifies a large fraction of the shredded galaxies so that we can pass reasonable information down to the user to help them distinguish shredded galaxies from blended objects.

Luckily we can do this without much extra work from the significance maps that we already have. It was noticed while creating the detection algorithm that most sub-structure peaks that are part of shredded galaxies are all detected on the same footprint in the finest wavelet scale that we use for detection. Even stars in extremely crowded fields rarely overlap in the same wavelet scale, and virtually never have more than two overlapping peaks on the same scale. On the other hand, extended objects like galaxies that have substructure peaks nearly always have 3 or more peaks detected at the same wavelet scale. This results in a useful heuristic: any peak in a starlet footprint with 2 or more other peaks is associated with other peaks by the same `structure_id`. This heuristic does occasionally flag blends that by chance have very nearby galaxies, as well as stars and galaxies connected to bright, saturated stars. In the future (i.e., before this is turned on by default in the science pipelines) we plan to separately identify those peaks in pipe_tasks when the other blending flags are set by marking them as part of a structure with saturated pixels in the center.

For larger galaxies this is still only a subset of the full galaxy. However, galaxies sufficiently large enough to be shredded beyond the reconstruction capabilities of this heuristic happens less than once per tract and likely will not be addressed until a future classifier is created.

```{figure} images/structure_hist.png
:name: structure_hist
:width: 100%

The distribution of peaks per structure in COSMOS 9813, patch 43. This only shows structures marked in the catalog, meaning that they have 3 or more peaks in them.
```

```{figure} images/shredded3_4.png
:name: fig-shredded3_4
:width: 100%

Examples of shredded galaxies marked as a single structure, with their peak detections marked.
```

```{figure} images/shredded2_mask.png
:name: fig-shredded2_mask
:width: 100%

Here we see a grand design spiral with many detections. These are rare and not perfect. Notice that only the top arm was associated with this galaxy. The left arm was split into multiple segments below the noise level so those will seep into the catalog undetected.
```

```{figure} images/shredded1_mask.png
:name: fig-shredded1_mask
:width: 100%

Here we see two or three sources that all merge on the same scale. This is also rare and while they are not all part of the same structure, marking them as part of a structure and not individual sources will prevent them from polluting the output catalog.
```

```{figure} images/saturated_structure.png
:name: saturated_structure
:width: 100%

Here we see that sometimes objects near a bright star or galaxy that is saturated in most bands can also result in being marked as part of a structure. These are also rare but are the most common form of incorrectly marked extended structures in the catalog.
```

### Detecting Footprints

The footprints detected in {ref}`detecting-on-significance-maps` cannot be used downstream in the deblender or measurement algorithms because those footprints were made in the starlet band-limited significance maps. By eliminating the low frequency signal we are able to obtain a more accurate peak catalog but would miss the flux in most galaxies.

#### Footprints in DM-52721

The detection code created in this ticket is designed to be a drop-in replacement for the current detection and merging pipeline tasks, which require footprints similar to the ones that are currently generated. Those are created in `MultiResolutionDetectionTask` using the same procedure as `SourceDetectionTask` with two key differences:
- Background estimation is never used.
- The footprints are detected directly on the χ² image.

This allows `MultiResolutionDetectionTask` to use the existing methods from `SourceDetectionTask` to generate footprints, clear their detection catalogs, and populate them with peaks that were detected in {ref}`merging-detections`. Any peaks that fall outside of a footprint are dropped, as they are assumed to be spurious detections that could not be associated with an above threshold region in the observed image.


#### Footprints in the future

Before DR1 we intend to implement a rigorous procedure for splitting up full patch blends so that we no longer have to skip blends above a certain size and/or density threshold. That algorithm is mostly left for its own technote, however we outline it here as it will hopefully replace the above footprint detection scheme in the near future.

Currently the science pipelines detect peaks and footprints, then initialize blends, then deblend using `scarlet_lite`. In the future initialization and footprint detection will be switched. The idea is to create monotonic footprints on the partially deconvolved images at the location of each peak, which will make it easier for us to segment large blends into populations of smaller blends that will fit into memory during fitting. This eliminates the need to run an extra footprint detection on each tract/patch combination, as the footprints will instead be the merged footprints created by overlapping monotonic initial scarlet models.

## Analysis

The new detection algorithm was tested on 2 tracts: 9813, a deep COSMOS tract with high SNR and 7517, a shallow wide field tract with low SNR.

### Source injected images

#### Completeness

The new algorithm is more complete than the legacy catalog in all regions except in the low SNR tract. We'll explain what we believe to be the cause of this discrepancy.

```{figure} images/completeness.png
:name: completeness
:width: 100%

The completeness of tracts 9813 and 7517.
```

#### 9813 COSMOS (High SNR)

```{figure} images/galaxy.png
:name: galaxy
:width: 100%

A small region of a COSMOS patch illustrating the difference between the legacy and new detection tasks. The legacy detections are the white x's, the white circles are peaks detected at both starlet scales, the cyan circles mark detections made in only the finest starlet scale, and the magenta circles mark sources found at only the low frequency starlet scale.
```

```{figure} images/galaxy_chi2.png
:name: galaxy_chi2
:width: 100%

The $\chi^2$ image of the galaxy from {numref}`Figure %s <galaxy>`.
```

```{figure} images/galaxy_undetected.png
:name: galaxy_undetected
:width: 100%

The galaxy from {numref}`Figure %s <galaxy>` with the legacy footprints subtracted. Notice the stray flux around the edges, likely due to local background subtraction in DynamicDetectionTask, and all of the undetected sources nearby.
```

```{figure} images/galaxy_new_footprint.png
:name: galaxy_new_footprint
:width: 100%

The galaxy from {numref}`Figure %s <galaxy>` with the new footprints subtracted. Notice the lack of stray flux outside of the footprints, indicating that they are sufficiently large to use for deblending and measurement. The extra flux at the bottom and the marked sources are edge sources that are in the edge region. Unlike the legacy catalog, which marks edge peaks during measurement, the new algorithm does not detect peaks at all in the edge region to avoid polluting the catalog with spurious sources (and because starlet detection is not valid in the edge region).
```

#### 7517 (Low SNR)

When we look at tract 7517 we see why it had so much better completeness: the detection threshold is set incorrectly and is much too low (as was investigated in DM-56625). This results in a lot of spurious detections along with the extra detections from that catalog. We expect that if we run this on purely simulated images we'll see a much lower purity in the legacy catalog vs the new one.

```{figure} images/noisy.png
:name: noisy
:width: 100%

A small region of a tract 7517 patch illustrating the difference between the legacy and new detection tasks. The legacy detections are the white x's, the white circles are peaks detected at both starlet scales, the cyan circles mark detections made in only the finest starlet scale, and the magenta circles mark sources found at only the low frequency starlet scale. Notice the high number of spurious detections in the legacy catalog.
```

```{figure} images/noisy_chi2.png
:name: noisy_chi2
:width: 100%

The $\chi^2$ image of the galaxy from {numref}`Figure %s <noisy>`. Here we see that if anything, the lower scale detections in the new catalog are also too sensitive and seem to potentially pick up spurious detections.
```

#### 5864 (Crowded)

We have not yet run on a crowded field with injected sources, however the by-eye results from tract 5864 show that the new algorithm appears to improve our detections in those regions as well. An added benefit of crowded fields is that nearly all point sources are separated by below threshold regions for point sources in all of our images, so nearly all sources are completely isolated in crowded fields, allowing us to build a very clean detection catalog modulo saturated regions.

```{figure} images/crowded1.png
:name: crowded1
:width: 100%

Multi-band image of a region in tract 5864, patch 43. The legacy detections are the white x's, the white circles are peaks detected at both starlet scales, the cyan circles mark detections made in only the finest starlet scale, and the magenta circles mark sources found at only the low frequency starlet scale.
```

```{figure} images/crowded1_chi2.png
:name: crowded1_chi2
:width: 100%

The $\chi^2$ image of the galaxy from {numref}`Figure %s <crowded1>`.
```

```{figure} images/crowded2.png
:name: crowded2
:width: 100%

Another sub-region of tract 5864, patch 43.
```

```{figure} images/crowded2_chi2.png
:name: crowded2_chi2
:width: 100%

The $\chi^2$ image of the galaxy from {numref}`Figure %s <crowded2>`.
```

### Simulated images

#### Background

While source injected images are sufficient for evaluating the different detection algorithms' completeness on real images, we have no way to calculate purity from them. Purity requires knowledge of all of the sources, down to magnitudes too faint to be detected, in order to know which detections are false positives. The simulated images were generated using a fork of Tom Sedgwick's [mock_lsst_image_generation](https://github.com/tmsedgwick/mock_lsst_image_generation) in [lsst-dm](https://github.com/lsst-dm/mock_lsst_image_generation), with a new [wrapper](https://github.com/lsst-dm/mock_gen) written as part of DM-52721 (the two together are referred to as `mock_gen` for the remainder of this document). `mock_gen` uses galsim to generate sources based on distributions from the COSMOS catalog, including PSFs with halos and diffraction spikes, galaxies with substructure, tidal streams, saturated sources, and nebulae.

The initial set of tests had all of those features turned on, creating a realistic looking set of images. The problem is that the main purpose of this exercise is to compare the purity of the different detection algorithms and we found that without having a way to know the locations of galaxy structure, halos, and other peaks generated by artifacts, the purity was lowered artificially by real peaks in the image that while looking realistic are not necessarily accurate measures of the algorithms' false positive rate. The final run used only Sérsic galaxies with two components and point sources and Moffat PSFs. While less realistic, it does give us the best metric to evaluate how pure each algorithm is in the presence of noise.

`mock_gen` was used to generate simulated input catalogs for two different patches. `ugrizy` coadds were created from each patch at 1yr, 5yr, and 10yr LSST depth to understand how detection changes as SNR increases, for a total of 6 patches that measurements were performed on.

#### Results

##### Completeness

Even though completeness can be calculated from the source injected images, it is still useful to look at the completeness of simulations. In this section we only show the r-band results, as the other bands are not qualitatively different and don't add anything to the discussion. However, {ref}`Appendix D <appendix-d>` shows plots for g- and i-band as well. Unsurprisingly all of the algorithms detect all stars brighter than 23 magnitude and most galaxies in the same range (Figures {numref}`%s <fig-mock_completeness_mag_star_r>`, {numref}`%s <fig-mock_completeness_mag_star_bright_r>`).

Looking at Figure {numref}`%s <fig-mock_completeness_mag_star_bright_r>` we see that the optimal stellar detection algorithm differs by epoch, with the scale 1 starlet coefficients performing best at high SNR and worst at low SNR for faint sources. This makes sense: we'll see shortly that at high SNR it is better able to detect nearby neighbors, which are more likely to be resolved at high SNR while at low SNR it is mostly missing the faint isolated sources that have higher significance in the wider kernel detection images.

The compensated Gaussian does well in all three epochs. It has a core identical to the legacy (matched filter) detection image, so we can infer that the far superior performance of the compensated Gaussian is due to its removal of backgrounds and neighbors as compared to the matched filter image, just as predicted by the theory (there may also be a small effect due to the different merging algorithms across bands, but that is not expected to be the dominant cause of the difference).
One thing to note is that in some cases the combination of starlet 1 and compensated Gaussian detections shows a lower completeness than just the starlet 1 coefficients. The reason has to do with merging: all of the same sources went into the catalog but in some cases (8 at 1yr, 16 at 5yr, 16 at 10yr) the compensated Gaussian position was used for the source location and it was moved just outside of the match radius.

```{figure} images/mock_completeness_mag_star_r.png
:name: fig-mock_completeness_mag_star_r
:width: 100%

Completeness of stars against magnitude in the r band of the 1, 5 and 10 year simulated coadds. For this and the following plots, `legacy` refers to the current `object_detection_merged` catalog results, `starlet1` and `starlet2` are the starlet catalog results for scales 1 and 2 respectively, `starlet` is the catalog that merges `starlet1` and `starlet2` using the algorithm described in {ref}`merging-detections`, `compensatedPsf` is the compensated Gaussian catalog, and `both` is the merged catalog of `starlet1` and `compensatedPsf`.
```

```{figure} images/mock_completeness_mag_star_bright_r.png
:name: fig-mock_completeness_mag_star_bright_r
:width: 100%

Completeness of stars brighter than magnitude 26 in the r band of the 1, 5 and 10 year simulated coadds.
```

The story is mostly the same for galaxies (Figures {numref}`%s <fig-mock_completeness_mag_galaxy_r>` and {numref}`%s <fig-mock_completeness_mag_galaxy_bright_r>`), with scale 1 starlets improving with SNR although in this case the compensated Gaussian is always better. This is expected from the theory. Galaxy profiles are wider than the PSF, so the narrower scale 1 starlets have lower SNR as described in {ref}`extended-sources` and {ref}`Appendix B <appendix-b>`. In terms of completeness, using two templates, either both starlet scales or scale 1 and compensated Gaussians, gives the best results.

```{figure} images/mock_completeness_mag_galaxy_r.png
:name: fig-mock_completeness_mag_galaxy_r
:width: 100%

Completeness of galaxies against magnitude in the r band of the 1, 5 and 10 year simulated coadds.
```

```{figure} images/mock_completeness_mag_galaxy_bright_r.png
:name: fig-mock_completeness_mag_galaxy_bright_r
:width: 100%

Completeness of galaxies brighter than magnitude 26 in the r band of the 1, 5 and 10 year simulated coadds.
```

Figure {numref}`%s <fig-mock_completeness_snr_r>` shows completeness plotted against the SNR of each peak. Here again we clearly see that catalogs made from combining the starlet scales or a starlet scale and the compensated Gaussian give the most complete catalogs at all epochs.

```{figure} images/mock_completeness_snr_r.png
:name: fig-mock_completeness_snr_r
:width: 100%

Completeness of all sources against peak SNR in the r band of the 1, 5 and 10 year simulated coadds.
```

Figures {numref}`%s <fig-mock_completeness_neighbor_star_1yr>`, {numref}`%s <fig-mock_completeness_neighbor_star_5yr>`, {numref}`%s <fig-mock_completeness_neighbor_star_10yr>`, {numref}`%s <fig-mock_completeness_neighbor_galaxy_1yr>`, {numref}`%s <fig-mock_completeness_neighbor_galaxy_5yr>`, and {numref}`%s <fig-mock_completeness_neighbor_galaxy_10yr>` show completeness as a function of distance from the nearest brighter neighbor. Here we see that the scale 1 starlets are picking up more sources in all but the lowest SNR images and bins. We also see the scale 2 starlets underwhelm in all epochs, at all SNR.


```{figure} images/mock_completeness_neighbor_star_1yr.png
:name: fig-mock_completeness_neighbor_star_1yr
:width: 100%

Completeness of stars against the distance to the nearest brighter source, in three bins of peak SNR, in the 1 year simulated coadds. Here and in the other neighbor plots, each source is counted once for every band in which it has a peak, using its SNR in that band, and the distance is to the nearest source that is brighter in that same band. The points from all 6 bands are combined in each panel. Distance bins with fewer than 5 peaks are not drawn.
```

```{figure} images/mock_completeness_neighbor_star_5yr.png
:name: fig-mock_completeness_neighbor_star_5yr
:width: 100%

Completeness of stars against the distance to the nearest brighter source, in three bins of peak SNR, in the 5 year simulated coadds.
```

```{figure} images/mock_completeness_neighbor_star_10yr.png
:name: fig-mock_completeness_neighbor_star_10yr
:width: 100%

Completeness of stars against the distance to the nearest brighter source, in three bins of peak SNR, in the 10 year simulated coadds.
```

```{figure} images/mock_completeness_neighbor_galaxy_1yr.png
:name: fig-mock_completeness_neighbor_galaxy_1yr
:width: 100%

Completeness of galaxies against the distance to the nearest brighter source, in three bins of peak SNR, in the 1 year simulated coadds.
```

```{figure} images/mock_completeness_neighbor_galaxy_5yr.png
:name: fig-mock_completeness_neighbor_galaxy_5yr
:width: 100%

Completeness of galaxies against the distance to the nearest brighter source, in three bins of peak SNR, in the 5 year simulated coadds.
```

```{figure} images/mock_completeness_neighbor_galaxy_10yr.png
:name: fig-mock_completeness_neighbor_galaxy_10yr
:width: 100%

Completeness of galaxies against the distance to the nearest brighter source, in three bins of peak SNR, in the 10 year simulated coadds.
```

##### Purity

Figures {numref}`%s <fig-mock_purity_1yr>`, {numref}`%s <fig-mock_purity_5yr>`, and {numref}`%s <fig-mock_purity_10yr>` show purity as a function of detection significance (we cannot use magnitude for these plots since the false positives don't have true magnitudes). Here we see that the legacy catalog is less pure for most epochs, at most significance levels. We should note that the dip in purity for bright sources is due to bright sources in the edge region of the image so that they do not have a peak in the catalog at the detection location but the legacy algorithm just marks the highest pixel closest to the edge region as a detection. The other algorithms detect peaks all the way to the image edge, and the plots here are made from that peak list, so they include the two edge sources. In the final catalog those peaks are removed: footprints cannot be built within the convolution border (11 pixels here), and peaks without a footprint are dropped.

At high SNR the starlet 1 coefficients are slightly better while at lower SNR the compensated Gaussian is more pure, with their combined catalog splitting the difference.


```{figure} images/mock_purity_1yr.png
:name: fig-mock_purity_1yr
:width: 100%

Purity against detection significance in the 1 year simulated coadds, for all detections (left) and for those above 3 sigma (right).
```

```{figure} images/mock_purity_5yr.png
:name: fig-mock_purity_5yr
:width: 100%

Purity against detection significance in the 5 year simulated coadds, for all detections (left) and for those above 3 sigma (right).
```

```{figure} images/mock_purity_10yr.png
:name: fig-mock_purity_10yr
:width: 100%

Purity against detection significance in the 10 year simulated coadds, for all detections (left) and for those above 3 sigma (right).
```

We investigated the dip in purity at mid-range $\chi$, where it seemed odd that for compensated Gaussians the purity is higher at 5 sigma as compared to 10 in the 5yr epoch. It turns out that the cause of this is an artifact of using a compensated filter. The profile of all of the compensated filters is a Mexican hat shape, with a positive core and a negative region surrounding the core. For galaxies with much brighter cores that fall off quickly as compared to their more extended disks, a slight dip can occur in the detection templates that results in a false peak in the disk. Figure {numref}`%s <fig-mock_unmatched_compensatedPsf_10yr_subset>` shows examples of this happening in the compensated filter images. This also happens in the starlet catalogs, however the narrower kernel of the scale 1 starlets makes this less likely to happen, although Figure {numref}`%s <fig-mock_unmatched_starlet1_10yr_subset>` does show some examples of false detections in galaxy disks as well.


```{figure} images/mock_unmatched_compensatedPsf_10yr_subset.png
:name: fig-mock_unmatched_compensatedPsf_10yr_subset
:width: 100%

The most significant compensated Gaussian detections with no simulated source within 5 pixels, in the 10 year i-band coadds.
```

```{figure} images/mock_unmatched_starlet1_10yr_subset.png
:name: fig-mock_unmatched_starlet1_10yr_subset
:width: 100%

The most significant scale 1 starlet detections with no simulated source within 5 pixels, in the 10 year i-band coadds.
```

##### Peak Location

The final quantity to measure is the distance between peak detections and the truth. This is performed on a pixel grid, since peak detections are all made on the pixel grid. We require matches to be less than 2 pixels, so all of the matches shown in the figures above are all within 2 pixels of the truth. Figure {numref}`%s <fig-mock_match_distance>` shows that all of the detection algorithms are comparable in terms of matching sources, with the compensated Gaussian being slightly better at detecting exactly on the true pixel location.

```{figure} images/mock_match_distance.png
:name: fig-mock_match_distance
:width: 100%

Distance between each matched simulated source and its detection, for each method.
```

## Conclusion

We have given a theoretical framework to justify the algorithms implemented for the new multi-band detection in the science pipelines. Using both source injection and simulated images we have compared the results of the current (legacy) detection in the science pipelines with two different starlet scales, a compensated Gaussian, and combinations of both, to find the best algorithm for the science pipelines. The winner seems to be to use both the scale 1 starlets, which are better at detecting blended sources, and compensated Gaussians, which are better at low SNR. Completeness is comparable using both starlet scales at the cost of lower purity.

We have also demonstrated a heuristic for detecting *most* spurious detections due to galaxy substructure. Future work will attempt to improve this algorithm, perhaps using a comparison of the templates between sources in a blend in the same way that SDSS used to remove "degenerate templates."

## References

```{bibliography}
```

(appendix-a)=
## Appendix A: The Significance and Survival of the $\chi^2$ Distribution

### Unclipped Significance

We define $\chi^2$ in $k$ dimensions as the distribution of

$$
r^2 = \sum_{i=1}^k z_i^2,
$$

where $z_i$ are independent unit Gaussians with joint probability density

$$
\begin{aligned}
p(z_1,...,z_k) &= p(z_1)p(z_2)...p(z_k) \\
&= (2\pi)^{-k/2}e^{-r^2/2}
\end{aligned}
$$

The normalizing constant is of course obtained by integrating over all of the variables, which amounts to an integral in cartesian coordinates

$$
\begin{aligned}
J &= \int_{-\infty}^\infty e^{-\sum_{i=1}^k z_i^2/2} d^k z \\
&= (2\pi)^{k/2}
\end{aligned}
$$

We define the tail probability $P(\chi^2>d)$ as the integral of $p(z_1,...z_k)$ over the region $r>\sqrt{d}$, outside the $k$-ball of radius $\sqrt{d}$. This is the probability that pure noise produces a $\chi^2$ value larger than $d$. Re-writing in spherical coordinates we can find the spherical normalizing constant (surface area of the unit $(k-1)$-sphere) as $A_k$ using

$$
J = A_k \int_0^\infty{e^{-r^2/2}r^{k-1}dr}.
$$

Substitute $t=r^2/2$, $dt=r dr$, so $dr=1/(\sqrt{2t})dt$ and $r^{k-1}dr=(2t)^{k/2-1}dt$ to get

$$
\begin{aligned}
J &= 2^{k/2-1} A_k \int_0^\infty{e^{-t}t^{k/2-1}dt}\\
&= 2^{k/2-1} A_k \Gamma \left( \frac{k}{2} \right)
\end{aligned}
$$

From the cartesian coordinate solution (the one used to normalize the joint probability density) we know that $J=(2\pi)^{k/2}$. Solving for $A_k$ gives

$$
A_k = \frac{2\pi^{k/2}}{\Gamma \left( \frac{k}{2} \right)}
$$

This allows us to calculate the tail probability using the joint probability density

$$
\begin{aligned}
P(\chi_k^2>d) &= \int_{\sqrt{d}}^\infty{(2\pi)^{-k/2} e^{-r^2/2}r^{k-1} \frac{2\pi^{k/2}}{\Gamma \left( \frac{k}{2} \right)} dr} \\
P(\chi_k^2>d) &= \frac{2^{1-k/2}}{\Gamma \left( \frac{k}{2} \right)} \int_{\sqrt{d}}^\infty{e^{-r^2/2}r^{k-1} dr}.
\end{aligned}
$$

Using the same substitution $t=r^2/2$, so that $r^{k-1}dr=2^{k/2-1}t^{k/2-1}dt$ and the lower bound becomes $d/2$, the factor $2^{k/2-1}$ cancels the prefactor $2^{1-k/2}$, which gives

$$
\begin{aligned}
P(\chi_k^2>d) &= \frac{1}{\Gamma \left( \frac{k}{2} \right)} \int_{d/2}^\infty{e^{-t}t^{k/2-1}dt}\\
P(\chi_k^2>d) &= \frac{\Gamma \left( \frac{k}{2}, \frac{d}{2} \right)}{\Gamma \left( \frac{k}{2} \right)}
\end{aligned}
$$(eq:chi2-sphere)

where $\Gamma \left( \frac{k}{2}, \frac{d}{2} \right)$ is the upper incomplete gamma function and $P(\chi^2>d)$ is the regularized upper incomplete gamma function.

When there is no clipping, the significance is given by

$$
P(D>d|\mathcal{H}_0) = P(\chi_B^2>d).
$$

### Clipped Significance

In the case of source detection we can reasonably assume that all sources contribute positive flux to the image, as even dust lanes and sources of absorption only dampen the flux reaching the detector. *If* our images are properly subtracted then we can treat all negative signals as noise and because we are squaring the images the sign of each pixel is lost. Fortunately there is a robust statistical method that allows us to clip pixels below zero, forcing our detection statistic to be non-negative. In statistics the concept of constrained $\chi^2$ distributions, including non-negativity, is not new {cite:p}`Chernoff1954,Kudo1963,Perlman1969,Barlow1972,SelfLiang1987,Shapiro1988` and can be referred to as a *chi-bar squared* distribution. In this section we'll outline the basic idea.

In {ref}`multi-band-detection-image` we saw that $\omega_b$ is a unit Gaussian when there is no signal (the null hypothesis $\mathcal{H}_0$ case), resulting in a 1/2 chance of a given pixel being positive, i.e. *surviving*. This means that the probability of $k$ bands surviving is given by

$$
P(k\ \textrm{survive}|\mathcal{H}_0) = 2^{-B}\binom{B}{k}
$$

where $B$ is the total number of bands. If exactly $k$ bands survive, $D_+$ is the sum of their $\omega_b^2$. A unit Gaussian is symmetric about zero, so restricting to $\omega_b>0$ does not change the distribution of $\omega_b^2$: each surviving term is still $\chi^2_1$, and the $k$ surviving terms are independent, so their sum is $\chi^2_k$. Therefore

$$
\begin{aligned}
P(D_+>d,\,k\ \textrm{survive}\,|\,\mathcal{H}_0) &= P(k\ \textrm{survive}|\mathcal{H}_0)\,P(D_+>d\,|\,k\ \textrm{survive},\mathcal{H}_0)\\
 &= 2^{-B}\binom{B}{k}P(\chi_k^2>d)
\end{aligned}
$$

To find the total probability that a clipped pixel is significant given $\mathcal{H}_0$ we just sum the probabilities to get

$$
\begin{aligned}
P(D_+>d|\mathcal{H}_0) &= \sum_{k=1}^B 2^{-B}\binom{B}{k} P(\chi_k^2>d) \\
P(D_+>d|\mathcal{H}_0) &= \sum_{k=1}^B 2^{-B}\binom{B}{k} \frac{\Gamma \left( \frac{k}{2}, \frac{d}{2} \right)}{\Gamma \left( \frac{k}{2} \right)}
\end{aligned}
$$

The sum starts at $k=1$ because when no bands survive, which happens with probability $2^{-B}$, $D_+=0$ and cannot exceed any $d>0$. As a check, for a single band ($B=1$) this gives $P(D_+>d|\mathcal{H}_0)=\tfrac12P(\chi^2_1>d)=1-\Phi(\sqrt d)$, so $\nu=\sqrt{D_+}=\omega$: the significance reduces to the usual single-band significance.

(appendix-b)=
## Appendix B: Implementation of a General Kernel

In this section we are interested in how using a general kernel $K$ in place of a matched filter affects our optimal detection statistic. We begin by defining a single pixel in an observation from [](#eq:observation-multiband)

$$
\begin{aligned}
M_j(x, y) &= F_j T_b \tilde{P_j}(x-x_0, y-y_0)+\epsilon_j(x, y) \\
V[\epsilon_j(x, y)] &= \sigma_j^2
\end{aligned}
$$

The raw response to the observation by our kernel $K$ is given by

$$
\begin{aligned}
S_j^{(\kappa)}(x_0, y_0) &= \sum_{x, y} K(x-x_0, y-y_0)M_j(x, y) \\
&= (\overleftarrow{K}\otimes M_j)(x_0, y_0)
\end{aligned}
$$

analogous to equation 21 in Zackay, where we now calculate $(\overleftarrow{K}\otimes M_j)(p)$, the correlation of $M$ with $K$ instead of $\tilde{P}$. We can find the expectation of $S_j^{(\kappa)}$ at $p=(x_0, y_0)$ using the general formulas from {cite:t}`2017ApJ...836..187Z` Appendix B

$$
\begin{aligned}
E[\theta] &= \sum_j \beta_j \mu_j T \\
V[\theta] &= \sum_j |\beta_j|^2\sigma_j^2,
\end{aligned}
$$

where $\mu_j(x, y) = F_j \tilde{P_j}(x-x_0, y-y_0)$ and $\beta_j(x, y) = K(x-x_0, y-y_0)$. This gives us

$$
\begin{aligned}
E[S_j^{(\kappa)}(x_0, y_0)] &= F_j T_b \sum_{x, y} K(x-x_0, y-y_0)\tilde{P_j}(x-x_0, y-y_0) \\
E[S_j^{(\kappa)}(x_0, y_0)] &= F_j T_b \left< K, \tilde{P_j} \right> \\
V[S_j^{(\kappa)}(x_0, y_0)] &= |K|^2 \sigma_j^2 = I_j^{(\kappa)}
\end{aligned}
$$

where $\left< K, \tilde{P_j} \right>$ is the inner product of the kernel and the template. We standardize using the same trick as before

$$
\begin{aligned}
\omega_j^{(\kappa)}(x_0, y_0) &= \frac{S_j^{(\kappa)}}{\sqrt{I_j^{(\kappa)}}}\\
&= \frac{(\overleftarrow{K}\otimes M_j)(x_0, y_0)}{|K| \sigma_j} \\
V[\omega_j^{(\kappa)}] &= 1 \\
a_j^{(\kappa)} &= E[\omega_j^{(\kappa)}] \\
&= E\left[\frac{S_j^{(\kappa)}(x_0, y_0)}{|K| \sigma_j}  \right] \\
&= \frac{F_jT_b \left<K, \tilde{P_j} \right>}{|K| \sigma_j}
\end{aligned}
$$

Notice that in the matched filter case, where $K=\tilde{P}_j$, we recover [](#eq:band-params). We can define the ratio of mean values, where $a_j=F_jT_b|\tilde{P_j}|/\sigma_j$ is the matched-filter value,

$$
\kappa_j = \frac{a_j^{(\kappa)}}{a_j} = \frac{\left<K, \tilde{P_j} \right>}{|K| |\tilde{P_j}|} \leq 1,
$$

where Cauchy-Schwarz gives the upper bound, so that

$$
a_j^{(\kappa)} = \kappa_j a_j.
$$


Finally we describe the general kernel statistics per band

$$
\begin{aligned}
S_b^{(\kappa)}(x_0, y_0) &= \sum_{j \in b} \frac{F_j}{\sigma_j^2} (\overleftarrow{K}\otimes M_j)(x_0, y_0) \\
V[S^{(\kappa)}_b] &= I^{(\kappa)}_b \\
&= \sum_{j \in b} \frac{F_j^2}{\sigma_j^4}|K|^2\sigma_j^2 \\
&= |K|^2 \sum_{j \in b} \frac{F_j^2}{\sigma_j^2} \\
E[S_b^{(\kappa)}(x_0, y_0)] &= T_b \sum_{j \in b} \frac{F_j^2}{\sigma_j^2} \left< K, \tilde{P_j} \right> \\
\omega^{(\kappa)}_b &= \frac{S_b^{(\kappa)}}{\sqrt{I^{(\kappa)}_b}} \\
&= \frac{\sum_{j \in b} \frac{F_j}{\sigma_j^2}(\overleftarrow{K}\otimes M_j)(x_0, y_0)}{|K|\sqrt{\sum_{j \in b} F_j^2/\sigma_j^2}}\\
\kappa_b &= \frac{\sum_{j \in b}\frac{F_j^2}{\sigma_j^2} \left<K, \tilde{P_j} \right>}{|K|\sqrt{\sum_{j\in b}F_j^2/\sigma_j^2}\sqrt{I_b}} \\
a^{(\kappa)}_b &= E[\omega^{(\kappa)}_b]\\
&= \frac{E[S^{(\kappa)}_b]}{\sqrt{I^{(\kappa)}_b}}\\
&= \kappa_b T_b \sqrt{I_b}.
\end{aligned}
$$

As a reminder, $\omega^{(\kappa)}_b$ is the normalized detection statistic while $a^{(\kappa)}_b$ is its mean, with $\kappa_b$ introduced to connect these expressions to [](#eq:band-params).

The important consequence of these expressions is that the null hypothesis is unchanged by the choice of kernel. Under $\mathcal{H}_0$, $E[S_b^{(\kappa)}]=0$ and $V[\omega_b^{(\kappa)}]=1$ for any $K$, and the $\omega_b^{(\kappa)}$ in different bands remain independent. So the clipped statistic $D_+^{(\kappa)}=\sum_b \textrm{max}(\omega_b^{(\kappa)},0)^2$ has exactly the same null distribution as $D_+$ ({ref}`Appendix A <appendix-a>`), and the conversion to the significance $\nu$ carries over unchanged. The kernel only affects the signal hypothesis $\mathcal{H}_1$. There the mean of each band is reduced from $a_b$ to $\kappa_b a_b$, so for the unclipped statistic the total squared signal to noise drops from $\sum_b a_b^2$ to $\sum_b \kappa_b^2 a_b^2$. In other words, using a kernel other than the matched filter does not change the false detection rate at a given threshold; it only reduces completeness, by an amount set by $\kappa_b$. This result assumes that $V[S_b^{(\kappa)}]$ is calculated correctly. For coadds with correlated noise, $|K|^2\sigma_j^2$ underestimates the variance, and the significance must be recalibrated for each kernel.

(appendix-c)=
## Appendix C: Handling a Nuisance Parameter

To simplify our expressions we'll recall the definition of $\mu$

$$
\mu_j(x, y) \equiv F_j \tilde{P_j}(x-x_0, y-y_0)
$$

and introduce a nuisance term whose shape $n_j(x,y)$ is known but amplitude $\beta_j$ is not known. For example, $n_j=1$ over a window $W$ around the source would be a flat local sky background and $n_j(x, y)=F_j P_j(x-x_n, y-y_n)$ would be a point source located at $(x_n, y_n)$. This allows us to rewrite a pixel in observation $j$ as

$$
M_j(x,y) = T_b \mu_j(x, y) + \beta_j n_j(x,y) + \epsilon_j(x, y)
$$(eq:nuisance)

where we still use $V[\epsilon_j] = \sigma_j^2$. We can use the log-likelihood for a single observation $j$

$$
\mathcal{L} = \textrm{const} - \frac{1}{2\sigma_j^2} \sum_{x,y} \left( M_j(x, y) - T_b \mu_j(x, y) - \beta_j n_j(x, y)  \right)^2
$$

to solve for the optimal $\beta_j$

$$
\begin{aligned}
\beta_j &= \frac{\sum_{x, y} n_j(x, y)(M_j(x, y) - T_b \mu_j(x, y))}{\sum_{x,y} n_j(x,y)^2} \\
&= \frac{\left< n_j, M_j - T_b \mu_j \right>}{\left< n_j, n_j \right>}
\end{aligned}
$$

We can define

$$
A_\perp = A-\frac{\left< n_j, A \right>}{\left< n_j, n_j \right>}n_j
$$

as the part of $A$ orthogonal to $n_j$.

Projecting both sides of [](#eq:nuisance) orthogonal to $n_j$ removes the nuisance term, since $(n_j)_\perp=0$, leaving

$$
M_{j\perp}(x,y) = T_b \mu_{j\perp}(x, y) + \epsilon_{j\perp}(x, y).
$$

$\beta_j$ is set to its best-fit value separately under $\mathcal{H}_0$ and $\mathcal{H}_1$, making this a profile likelihood ratio. Under $\mathcal{H}_0$ the best-fit residual is $M_{j\perp}$, and under $\mathcal{H}_1$ it is $M_{j\perp}-T_b\mu_{j\perp}$, giving

$$
\begin{aligned}
\mathcal{L} &= \frac{1}{2\sigma_j^2} \sum_{x,y} M_{j\perp}^2 - \frac{1}{2\sigma_j^2} \sum_{x,y} (M_{j\perp}-T_b \mu_{j\perp})^2 \\
&= \frac{T_b}{\sigma_j^2} \sum_{x,y} M_{j\perp}\mu_{j\perp} - \frac{T_b^2}{2\sigma_j^2} \sum_{x,y} \mu_{j\perp}^2.
\end{aligned}
$$

We can further simplify when we notice that

$$
\begin{aligned}
\sum_{x,y}n_j\mu_{j\perp} &= \sum_{x,y} n_j \mu_j - \frac{\sum_{x',y'}n_j \mu_j}{\sum_{x',y'} n_j^2}\sum_{x,y} n_j^2\\
&=0.
\end{aligned}
$$

We expand

$$
\begin{aligned}
\sum_{x,y} M_{j\perp}\mu_{j\perp} &= \sum_{x, y} M_j \mu_{j\perp} - \frac{\sum_{x',y'}n_j M_j}{\sum_{x',y'} n_j^2}\sum_{x,y} n_j\mu_{j\perp} \\
&= \sum_{x, y} M_j \mu_{j\perp},
\end{aligned}
$$

since the second term is zero. This gives us the log-likelihood

$$
\begin{aligned}
\mathcal{L} &= \frac{T_b}{\sigma_j^2}\sum_{x,y} M_j \mu_{j\perp} - \frac{T_b^2}{2\sigma_j^2}\sum_{x,y}\mu_{j\perp}^2 \\
&\simeq \frac{T_b}{\sigma_j^2}\sum_{x,y} M_j \mu_{j\perp},
\end{aligned}
$$(eq:nuisance-statistic)

which is identical to [](#eq:log-statistic) with $\mu_j \rightarrow \mu_{j\perp}$. This allows us to find

$$
\begin{aligned}
S_j &=\sum_{x,y} \frac{\mu_{j\perp} M_j}{\sigma_j^2} \\
I_j &= \sum_{x,y}\frac{\mu_{j\perp}^2}{\sigma_j^2} \\
&= \frac{|\mu_{j\perp}|^2}{\sigma_j^2}.
\end{aligned}
$$

The squared signal-to-noise of $S_j$ follows from [](#eq:expected-I) and [](#eq:variance-I): $(\textrm{S/N})^2=E[S_j|\mathcal{H}_1]^2/V[S_j]=T_b^2I_j$. This holds with the nuisance present, because $\sum_{x,y}n_j\mu_{j\perp}=0$ removes $\beta_j$ from $E[S_j]$. Comparing to the case with no nuisance, where $I_j=|\mu_j|^2/\sigma_j^2$, gives

$$
\begin{aligned}
\frac{(\textrm{S/N})^2}{(\textrm{S/N})^2_\textrm{no nuisance}} &= \frac{|\mu_{j\perp}|^2}{|\mu_j|^2} \\
&= 1-\frac{\left< n_j, \mu_j \right>^2}{|n_j|^2|\mu_j|^2}.
\end{aligned}
$$

The second line uses the orthogonality of $\mu_{j\perp}$ and $n_j$: $\left<\mu_{j\perp},\mu_{j\perp}\right>=\left<\mu_{j\perp},\mu_j\right>$, so $|\mu_{j\perp}|^2 = |\mu_j|^2-\left<n_j,\mu_j\right>^2/|n_j|^2$.

Defining $\cos\theta_j\equiv\left<n_j,\mu_j\right>/(|n_j||\mu_j|)$, the overlap between the source template and the nuisance shape, the fraction of the squared signal-to-noise that survives is $\sin^2\theta_j$. A nuisance that doesn't overlap or looks nothing like the source ($\theta_j=\pi/2$) costs nothing, while one with the same shape in the same place as the source ($\theta_j=0$) makes detection impossible.

(appendix-d)=
## Appendix D: Simulation plots in other bands

This section just shows g- and i-band completeness plots. They are not qualitatively different than the ones in the r-band but are shown here for those interested.

```{figure} images/mock_completeness_mag_star_g.png
:name: fig-mock_completeness_mag_star_g
:width: 100%

Completeness of stars against magnitude in the g band of the 1, 5 and 10 year simulated coadds.
```

```{figure} images/mock_completeness_mag_star_bright_g.png
:name: fig-mock_completeness_mag_star_bright_g
:width: 100%

Completeness of stars brighter than magnitude 26 in the g band of the 1, 5 and 10 year simulated coadds.
```

```{figure} images/mock_completeness_mag_star_i.png
:name: fig-mock_completeness_mag_star_i
:width: 100%

Completeness of stars against magnitude in the i band of the 1, 5 and 10 year simulated coadds.
```

```{figure} images/mock_completeness_mag_star_bright_i.png
:name: fig-mock_completeness_mag_star_bright_i
:width: 100%

Completeness of stars brighter than magnitude 26 in the i band of the 1, 5 and 10 year simulated coadds.
```

```{figure} images/mock_completeness_mag_galaxy_g.png
:name: fig-mock_completeness_mag_galaxy_g
:width: 100%

Completeness of galaxies against magnitude in the g band of the 1, 5 and 10 year simulated coadds.
```

```{figure} images/mock_completeness_mag_galaxy_bright_g.png
:name: fig-mock_completeness_mag_galaxy_bright_g
:width: 100%

Completeness of galaxies brighter than magnitude 26 in the g band of the 1, 5 and 10 year simulated coadds.
```

```{figure} images/mock_completeness_mag_galaxy_i.png
:name: fig-mock_completeness_mag_galaxy_i
:width: 100%

Completeness of galaxies against magnitude in the i band of the 1, 5 and 10 year simulated coadds.
```

```{figure} images/mock_completeness_mag_galaxy_bright_i.png
:name: fig-mock_completeness_mag_galaxy_bright_i
:width: 100%

Completeness of galaxies brighter than magnitude 26 in the i band of the 1, 5 and 10 year simulated coadds.
```

```{figure} images/mock_completeness_snr_g.png
:name: fig-mock_completeness_snr_g
:width: 100%

Completeness of all sources against peak SNR in the g band of the 1, 5 and 10 year simulated coadds.
```

```{figure} images/mock_completeness_snr_i.png
:name: fig-mock_completeness_snr_i
:width: 100%

Completeness of all sources against peak SNR in the i band of the 1, 5 and 10 year simulated coadds.
```