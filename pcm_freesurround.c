/*

     FreeSurround Output Plugin

    Copyright (c) 2009 Michel Cailhol
    Based on foo_dsp_freesurround (c) 2007-2010 Christian Kothe
    Modified in December 2026: ported to the newer FreeSurround decoder, added
    ambience extraction, multichannel input, more layouts and 32 bit support

    This program is free software; you can redistribute it and/or
    modify it under the terms of the GNU General Public License
    as published by the Free Software Foundation; either version 2
    of the License, or (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program; if not, write to the Free Software
    Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <alsa/asoundlib.h>
#include <alsa/pcm_external.h>
#include <fftw3.h>
#include "channelmaps.h"

#define PI 3.14159265358979323846
#define FS_MAX_CHANNELS (FS_LFE + 1)
#define ACTIVE_LEVEL 4
#define ACTIVE_TIME 10
#define MAX_DELAY 8192
#define AMBIENCE_TIME 200
#define DECORRELATION_TIME 10

static const double epsilon = 0.000001;

enum { IN_FL, IN_FR, IN_RL, IN_RR, IN_FC, IN_LFE, MAX_INPUTS };

static const unsigned int input_chmap[MAX_INPUTS] = {
	SND_CHMAP_FL, SND_CHMAP_FR, SND_CHMAP_RL, SND_CHMAP_RR, SND_CHMAP_FC, SND_CHMAP_LFE
};
static const unsigned int input_counts[] = {2, MAX_INPUTS};
static const unsigned int input_formats[] = {SND_PCM_FORMAT_S16, SND_PCM_FORMAT_S32, SND_PCM_FORMAT_FLOAT};

static const enum fs_channel_id output_order[] = {
	FS_FL, FS_FR, FS_BL, FS_BR, FS_FC, FS_LFE, FS_SCL, FS_SCR, FS_FCL,
	FS_FCR, FS_BC, FS_SFL, FS_SFR, FS_SBL, FS_SBR, FS_BCL, FS_BCR
};

// running averages of the left/right powers and their cross spectrum, per frequency
struct fs_stats {
	float *ll, *rr, *re, *im;
	double keep;
};

typedef struct snd_pcm_fsupmix {
	snd_pcm_extplug_t ext;
	const struct fs_layout *layout;
	unsigned int block_size;
	unsigned int ring_mask;

	float circular_wrap;
	float shift;
	float depth;
	float focus;
	float front_separation;
	float rear_separation;
	float lfe_low, lfe_high;
	float lo_cut, hi_cut;
	float gain, lfe_gain;
	float center;
	float smoothing;
	float ambience;
	float rear_delay;
	double main_scale, lfe_scale;
	int bass_redirection;
	unsigned int phase_mode;
	snd_pcm_format_t output_format;
	float phase_offset[FS_MAX_CHANNELS];
	unsigned int slot[FS_MAX_CHANNELS];
	int surround[FS_MAX_CHANNELS];
	float ambience_share[FS_MAX_CHANNELS];
	int fl, fc, fr;

	struct fs_stats steering_stats, ambience_stats;
	float *decorrelation[FS_MAX_CHANNELS];
	float *delay[FS_MAX_CHANNELS];
	unsigned int delay_size, delay_pos;

	float *wnd;
	float *in[MAX_INPUTS];
	float mix[MAX_INPUTS][FS_MAX_CHANNELS];
	unsigned int active[MAX_INPUTS];
	unsigned int fill;
	float *lt, *rt, *dst;
	fftwf_complex *lf, *rf;
	fftwf_complex *signal[FS_MAX_CHANNELS];
	fftwf_plan forward_l, forward_r, inverse;
	float *acc[FS_MAX_CHANNELS];
	float *out[FS_MAX_CHANNELS];
	unsigned int out_count;
	unsigned int out_read;
} snd_pcm_fsupmix_t;


static inline void *area_addr(const snd_pcm_channel_area_t *area, snd_pcm_uframes_t offset) {
	unsigned int bitofs = area->first + area->step * offset;
	return (char *) area->addr + bitofs / 8;
}

static inline unsigned int area_step(const snd_pcm_channel_area_t *area) {
	return area->step / 8;
}

static inline double sqr(double x) { return x*x; }
static inline double clamp(double x) { return x < -1 ? -1 : (x > 1 ? 1 : x); }
static inline int sign(double x) { return x < 0 ? -1 : (x > 0 ? 1 : 0); }

static inline void set_polar(float *z, double a, double p) {
	z[0] = a*cos(p);
	z[1] = a*sin(p);
}

static inline void add_polar(float *z, double a, double p) {
	z[0] += a*cos(p);
	z[1] += a*sin(p);
}

// samples are handled in 16 bit units internally, whatever the format
static inline float read_sample(const char *p, snd_pcm_format_t format) {
	switch (format) {
	case SND_PCM_FORMAT_S32:
		return *(const int *)p/65536.0f;
	case SND_PCM_FORMAT_FLOAT:
		return *(const float *)p*32768.0f;
	default:
		return *(const short *)p;
	}
}

static inline void write_sample(char *p, snd_pcm_format_t format, double v) {
	if (format == SND_PCM_FORMAT_S32)
		*(int *)p = lrint(fmax(-2147483648.0, fmin(2147483647.0, v*65536)));
	else
		*(short *)p = lrint(fmax(-32768, fmin(32767, v)));
}

// get the distance of the soundfield edge, along a given angle
static inline double edge_distance(double a) {
	return fmin(sqrt(1 + sqr(tan(a))), sqrt(1 + sqr(1/tan(a))));
}

// get the index (and fractional offset!) in a piecewise-linear channel allocation grid
static inline int map_to_grid(double *x) {
	double gp = ((*x + 1)*0.5)*(FS_GRID_RES - 1);
	double i = fmin(FS_GRID_RES - 2, floor(gp));
	*x = gp - i;
	return (int)i;
}

// transform amp/phase difference space into x/y soundfield space
static void transform_decode(double a, double p, double *x, double *y) {
	*x = clamp(1.0047*a + 0.46804*a*p*p*p - 0.2042*a*p*p*p*p + 0.0080586*a*p*p*p*p*p*p*p - 0.0001526*a*p*p*p*p*p*p*p*p*p*p
		- 0.073512*a*a*a*p - 0.2499*a*a*a*p*p*p*p + 0.016932*a*a*a*p*p*p*p*p*p*p - 0.00027707*a*a*a*p*p*p*p*p*p*p*p*p*p
		+ 0.048105*a*a*a*a*a*p*p*p*p*p*p*p - 0.0065947*a*a*a*a*a*p*p*p*p*p*p*p*p*p*p + 0.0016006*a*a*a*a*a*p*p*p*p*p*p*p*p*p*p*p
		- 0.0071132*a*a*a*a*a*a*a*p*p*p*p*p*p*p*p*p + 0.0022336*a*a*a*a*a*a*a*p*p*p*p*p*p*p*p*p*p*p
		- 0.0004804*a*a*a*a*a*a*a*p*p*p*p*p*p*p*p*p*p*p*p);
	*y = clamp(0.98592 - 0.62237*p + 0.077875*p*p - 0.0026929*p*p*p*p*p + 0.4971*a*a*p - 0.00032124*a*a*p*p*p*p*p*p
		+ 9.2491e-006*a*a*a*a*p*p*p*p*p*p*p*p*p*p + 0.051549*a*a*a*a*a*a*a*a + 1.0727e-014*a*a*a*a*a*a*a*a*a*a);
}

// wrap the soundfield around the listener; refangle is the angle of the front stage in degrees
static void transform_circular_wrap(double *x, double *y, double refangle) {
	double baseangle = PI/2, ang, len;

	if (refangle == 90)
		return;
	refangle = refangle*PI/180;
	ang = atan2(*x, *y);
	len = sqrt(*x * *x + *y * *y) / edge_distance(ang);
	if (fabs(ang) < baseangle/2)
		ang *= refangle/baseangle;
	else
		ang = PI - (-(((refangle - 2*PI)*(PI - fabs(ang))*sign(ang))/(2*PI - baseangle)));
	len = len*edge_distance(ang);
	*x = clamp(sin(ang)*len);
	*y = clamp(cos(ang)*len);
}

static void transform_focus(double *x, double *y, double focus) {
	double ang, len;

	if (focus == 0)
		return;
	ang = atan2(*x, *y);
	len = clamp(sqrt(*x * *x + *y * *y) / edge_distance(ang));
	len = focus > 0 ? 1 - pow(1 - len, 1 + focus*20) : pow(len, 1 - focus*20);
	len = len*edge_distance(ang);
	*x = clamp(sin(ang)*len);
	*y = clamp(cos(ang)*len);
}

// set the phase shifting mode for decoding, applied in full to the rearmost channels
	// 0 = (+0°,+0°)   - music mode
	// 1 = (+0°,+180°) - PowerDVD compatibility
	// 2 = (+180°,+0°) - BeSweet compatibility
	// 3 = (-90°,+90°) - experimental exact reconstuction; not clear whether this is entirely correct
static void set_phase_mode(snd_pcm_fsupmix_t *fsmix) {
	static const double modes[4][2] = {{0,0},{0,PI},{PI,0},{-PI/2,PI/2}};
	const double *mode = modes[fsmix->phase_mode];
	const struct fs_layout *layout = fsmix->layout;
	unsigned int c;

	for (c = 0; c < layout->channels - 1; c++) {
		double rearness = (1 - layout->ysf[c])/2;
		double offset = layout->xsf[c] < 0 ? mode[0] : (layout->xsf[c] > 0 ? mode[1] : (mode[0] + mode[1])/2);
		fsmix->phase_offset[c] = rearness*offset;
	}
}

static void set_channel_roles(snd_pcm_fsupmix_t *fsmix) {
	const struct fs_layout *layout = fsmix->layout;
	unsigned int c, left = 0;

	fsmix->fl = fsmix->fc = fsmix->fr = -1;
	for (c = 0; c < layout->channels - 1; c++) {
		if (layout->ids[c] == FS_FL)
			fsmix->fl = c;
		else if (layout->ids[c] == FS_FC)
			fsmix->fc = c;
		else if (layout->ids[c] == FS_FR)
			fsmix->fr = c;
		fsmix->surround[c] = layout->ysf[c] <= 0;
		if (fsmix->surround[c] && layout->xsf[c] < 0)
			left++;
	}
	for (c = 0; c < layout->channels - 1; c++)
		if (fsmix->surround[c] && layout->xsf[c] != 0)
			fsmix->ambience_share[c] = 1/sqrt(left);
	if (!left)
		fsmix->ambience = 0;
}

// where the discrete center, rear and LFE inputs go; FL and FR pass through the decoder instead
static void set_input_mix(snd_pcm_fsupmix_t *fsmix) {
	const struct fs_layout *layout = fsmix->layout;
	int has_rears = 0;
	unsigned int c;

	for (c = 0; c < layout->channels - 1; c++) {
		if (fsmix->ambience_share[c] > 0) {
			fsmix->mix[layout->xsf[c] < 0 ? IN_RL : IN_RR][c] = fsmix->ambience_share[c];
			has_rears = 1;
		}
	}
	if (!has_rears)
		fsmix->mix[IN_RL][fsmix->fl] = fsmix->mix[IN_RR][fsmix->fr] = sqrt(0.5);
	if (fsmix->fc >= 0)
		fsmix->mix[IN_FC][fsmix->fc] = 1;
	else
		fsmix->mix[IN_FC][fsmix->fl] = fsmix->mix[IN_FC][fsmix->fr] = sqrt(0.5);
	fsmix->mix[IN_LFE][layout->channels - 1] = 1;
}

// players may send silent channels along with stereo, so only trust inputs that carried sound recently
static void detect_active_inputs(snd_pcm_fsupmix_t *fsmix) {
	unsigned int hop = fsmix->block_size/2, i, k;

	for (i = 0; i < fsmix->ext.channels; i++) {
		if (fsmix->active[i])
			fsmix->active[i]--;
		for (k = hop; k < 2*hop; k++) {
			if (fabsf(fsmix->in[i][k]) > ACTIVE_LEVEL) {
				fsmix->active[i] = ACTIVE_TIME*fsmix->ext.rate/hop;
				break;
			}
		}
	}
}

static void set_output_slots(snd_pcm_fsupmix_t *fsmix) {
	const struct fs_layout *layout = fsmix->layout;
	unsigned int o, c, slot = 0;

	for (o = 0; o < sizeof(output_order)/sizeof(output_order[0]); o++)
		for (c = 0; c < layout->channels; c++)
			if (layout->ids[c] == output_order[o])
				fsmix->slot[c] = slot++;
}


static void update_stats(struct fs_stats *s, unsigned int f, const float *l, const float *r) {
	double keep = s->keep, add = 1 - keep;

	s->ll[f] = keep*s->ll[f] + add*(l[0]*l[0] + l[1]*l[1]);
	s->rr[f] = keep*s->rr[f] + add*(r[0]*r[0] + r[1]*r[1]);
	s->re[f] = keep*s->re[f] + add*(l[0]*r[0] + l[1]*r[1]);
	s->im[f] = keep*s->im[f] + add*(l[1]*r[0] - l[0]*r[1]);
}

// estimate which share of the left/right power is ambience: equally loud on both sides, but unrelated
static double ambience_shares(const struct fs_stats *s, unsigned int f, double *left, double *right) {
	double ll = s->ll[f], rr = s->rr[f], bias = (1 - s->keep)/(1 + s->keep);
	double coherence, power;

	*left = *right = 0;
	if (ll < epsilon || rr < epsilon)
		return 0;
	// short averages make unrelated signals look partly related, correct for that
	coherence = fmax(0, ((sqr(s->re[f]) + sqr(s->im[f]))/(ll*rr) - bias)/(1 - bias));
	power = fmax(0, (ll + rr - sqrt(sqr(ll - rr) + 4*coherence*ll*rr))/2);
	*left = fmin(1, power/ll);
	*right = fmin(1, power/rr);
	return power;
}

// below 1 moves the center into front left/right, above 1 moves what those share into the center
static void adjust_center(const snd_pcm_fsupmix_t *fsmix, double center, double *gains) {
	double moved;

	if (fsmix->fc < 0 || center == 1)
		return;
	if (center < 1) {
		moved = gains[fsmix->fc]*sqrt((1 - center*center)/2);
		gains[fsmix->fl] += moved;
		gains[fsmix->fr] += moved;
		gains[fsmix->fc] *= center;
	} else {
		moved = (center - 1)*fmax(0, fmin(gains[fsmix->fl], gains[fsmix->fr]));
		gains[fsmix->fl] -= moved;
		gains[fsmix->fr] -= moved;
		gains[fsmix->fc] += moved*sqrt(2);
	}
}

// decode the current window and append the finished half block to the output ring
static void process_block(snd_pcm_fsupmix_t *fsmix) {
	const struct fs_layout *layout = fsmix->layout;
	unsigned int N = fsmix->block_size, hop = N/2, lfe = layout->channels - 1;
	unsigned int write = fsmix->out_read + fsmix->out_count;
	unsigned int f, k, c, i;
	int has_center, has_rears;
	double center, ambience;

	detect_active_inputs(fsmix);
	has_center = fsmix->active[IN_FC] > 0;
	has_rears = fsmix->active[IN_RL] > 0 || fsmix->active[IN_RR] > 0;
	center = has_center ? 0 : fsmix->center;
	ambience = has_rears ? 0 : fsmix->ambience;

	for (k = 0; k < N; k++) {
		fsmix->lt[k] = fsmix->wnd[k]*fsmix->in[0][k];
		fsmix->rt[k] = fsmix->wnd[k]*fsmix->in[1][k];
	}
	fftwf_execute(fsmix->forward_l);
	fftwf_execute(fsmix->forward_r);

	for (c = 0; c <= lfe; c++) {
		set_polar(fsmix->signal[c][0], 0, 0);
		set_polar(fsmix->signal[c][N/2], 0, 0);
	}

	for (f = 1; f < N/2; f++) {
		const float *lf = fsmix->lf[f], *rf = fsmix->rf[f];
		double ampL = hypot(lf[0], lf[1]), ampR = hypot(rf[0], rf[1]);
		double phaseL = atan2(lf[1], lf[0]), phaseR = atan2(rf[1], rf[0]);
		double ampDiff = clamp((ampL + ampR < epsilon) ? 0 : (ampR - ampL)/(ampR + ampL));
		double phaseDiff = fabs(phaseL - phaseR);
		double phase_of[3], gains[FS_MAX_CHANNELS], amp_total, main_amp, power = 0, lfe_level = 0, x, y;
		double ambL = 0, ambR = 0;
		int p, q;

		if (phaseDiff > PI)
			phaseDiff = 2*PI - phaseDiff;

		if (has_center && has_rears) {
			for (c = 0; c <= lfe; c++)
				set_polar(fsmix->signal[c][f], 0, 0);
			set_polar(fsmix->signal[fsmix->fl][f], ampL*fsmix->main_scale, phaseL);
			set_polar(fsmix->signal[fsmix->fr][f], ampR*fsmix->main_scale, phaseR);
			continue;
		}

		if (ambience > 0 || fsmix->smoothing > 0) {
			struct fs_stats *s = ambience > 0 ? &fsmix->ambience_stats : &fsmix->steering_stats;
			double avgL, avgR, ambient = 0;

			update_stats(s, f, lf, rf);
			if (ambience > 0)
				ambient = ambience_shares(s, f, &ambL, &ambR);
			avgL = sqrt(fmax(0, s->ll[f] - ambient));
			avgR = sqrt(fmax(0, s->rr[f] - ambient));
			ampDiff = clamp((avgL + avgR < epsilon) ? 0 : (avgR - avgL)/(avgR + avgL));
			phaseDiff = fabs(atan2(s->im[f], s->re[f]));
		}

		transform_decode(ampDiff, phaseDiff, &x, &y);
		transform_circular_wrap(&x, &y, fsmix->circular_wrap);
		y = clamp(y - fsmix->shift);
		y = clamp(1 - (1 - y)*fsmix->depth);
		transform_focus(&x, &y, fsmix->focus);
		if (has_rears)
			y = 1;
		x = clamp(x*(fsmix->front_separation*(1 + y)/2 + fsmix->rear_separation*(1 - y)/2));

		amp_total = sqrt(ampL*ampL + ampR*ampR);
		phase_of[0] = phaseL;
		phase_of[1] = atan2(lf[1] + rf[1], lf[0] + rf[0]);
		phase_of[2] = phaseR;
		p = map_to_grid(&x);
		q = map_to_grid(&y);

		if (fsmix->bass_redirection && f < fsmix->hi_cut)
			lfe_level = f < fsmix->lo_cut ? 1 : 0.5*(1 + cos(PI*(f - fsmix->lo_cut)/(fsmix->hi_cut - fsmix->lo_cut)));

		for (c = 0; c < lfe; c++) {
			const fs_grid *a = layout->alloc[c];
			gains[c] = (1 - x)*(1 - y)*(*a)[q][p] + x*(1 - y)*(*a)[q][p + 1]
				+ (1 - x)*y*(*a)[q + 1][p] + x*y*(*a)[q + 1][p + 1];
		}
		adjust_center(fsmix, center, gains);
		for (c = 0; c < lfe; c++)
			power += sqr(gains[c]);
		// the maps lose up to 5dB depending on position, keep the input power instead
		main_amp = (1 - lfe_level)*fsmix->main_scale;
		ambL = main_amp*ampL*sqrt(ambL);
		ambR = main_amp*ampR*sqrt(ambR);
		main_amp = sqrt(fmax(0, sqr(main_amp*amp_total) - sqr(ambL) - sqr(ambR)));
		main_amp = power > epsilon ? main_amp/sqrt(power) : 0;
		for (c = 0; c < lfe; c++)
			set_polar(fsmix->signal[c][f], main_amp*gains[c],
				phase_of[1 + sign(layout->xsf[c])] + fsmix->phase_offset[c]);
		if (ambience > 0) {
			double front = sqrt(1 - ambience), rear = sqrt(ambience);

			add_polar(fsmix->signal[fsmix->fl][f], front*ambL, phaseL);
			add_polar(fsmix->signal[fsmix->fr][f], front*ambR, phaseR);
			for (c = 0; c < lfe; c++)
				if (fsmix->ambience_share[c] > 0)
					add_polar(fsmix->signal[c][f], rear*fsmix->ambience_share[c]*(layout->xsf[c] < 0 ? ambL : ambR),
						phase_of[1 + sign(layout->xsf[c])] + fsmix->decorrelation[c][f]);
		}
		set_polar(fsmix->signal[lfe][f], amp_total*lfe_level*fsmix->lfe_scale, phase_of[1]);
	}

	for (c = 0; c <= lfe; c++) {
		float *acc = fsmix->acc[c];

		fftwf_execute_dft_c2r(fsmix->inverse, fsmix->signal[c], fsmix->dst);
		for (k = 0; k < N; k++)
			acc[k] += fsmix->wnd[k]*fsmix->dst[k];
		for (k = 0; k < hop; k++) {
			float v = acc[k];

			if (fsmix->surround[c] && fsmix->delay_size) {
				float *delayed = &fsmix->delay[c][(fsmix->delay_pos + k) % fsmix->delay_size];
				float old = *delayed;
				*delayed = v;
				v = old;
			}
			for (i = IN_RL; i < fsmix->ext.channels; i++)
				v += fsmix->main_scale*fsmix->mix[i][c]*fsmix->in[i][k];
			fsmix->out[c][(write + k) & fsmix->ring_mask] = v;
		}
		memmove(acc, acc + hop, hop*sizeof(*acc));
		memset(acc + hop, 0, hop*sizeof(*acc));
	}
	fsmix->out_count += hop;
	if (fsmix->delay_size)
		fsmix->delay_pos = (fsmix->delay_pos + hop) % fsmix->delay_size;

	for (c = 0; c < MAX_INPUTS; c++)
		memmove(fsmix->in[c], fsmix->in[c] + hop, hop*sizeof(float));
	fsmix->fill = 0;
}


/*
 * transfer callback
 */
static snd_pcm_sframes_t fs_transfer(snd_pcm_extplug_t *ext,
	       const snd_pcm_channel_area_t *dst_areas,
	       snd_pcm_uframes_t dst_offset,
	       const snd_pcm_channel_area_t *src_areas,
	       snd_pcm_uframes_t src_offset,
	       snd_pcm_uframes_t size)
{
	snd_pcm_fsupmix_t *fsmix = (snd_pcm_fsupmix_t *)ext;
	unsigned int hop = fsmix->block_size/2;
	unsigned int c;
	snd_pcm_uframes_t k;

	if (size > hop - fsmix->fill)
		size = hop - fsmix->fill;

	for (c = 0; c < ext->channels; c++) {
		const char *src = area_addr(src_areas + c, src_offset);
		unsigned int step = area_step(src_areas + c);
		float *in = fsmix->in[c] + hop + fsmix->fill;

		for (k = 0; k < size; k++, src += step)
			in[k] = read_sample(src, ext->format);
	}
	fsmix->fill += size;

	if (fsmix->fill == hop)
		process_block(fsmix);

	for (c = 0; c < fsmix->layout->channels; c++) {
		const snd_pcm_channel_area_t *area = dst_areas + fsmix->slot[c];
		char *dst = area_addr(area, dst_offset);
		unsigned int step = area_step(area);

		for (k = 0; k < size; k++, dst += step)
			write_sample(dst, fsmix->output_format, fsmix->out[c][(fsmix->out_read + k) & fsmix->ring_mask]);
	}
	fsmix->out_read = (fsmix->out_read + size) & fsmix->ring_mask;
	fsmix->out_count -= size;

	return size;
}


static void reset_stats(snd_pcm_fsupmix_t *fsmix, struct fs_stats *s, double time, unsigned int rate)
{
	size_t size = (fsmix->block_size/2 + 1)*sizeof(float);

	memset(s->ll, 0, size);
	memset(s->rr, 0, size);
	memset(s->re, 0, size);
	memset(s->im, 0, size);
	s->keep = time > 0 ? exp(-1000.0*(fsmix->block_size/2)/(rate*time)) : 0;
}

// a different slowly wandering phase per channel, delaying each frequency by up to DECORRELATION_TIME ms
static void set_decorrelation(snd_pcm_fsupmix_t *fsmix, unsigned int rate)
{
	double step = fmin(PI, 2*PI*rate/fsmix->block_size*DECORRELATION_TIME/1000);
	unsigned int c, f, seed = 1;

	for (c = 0; c < fsmix->layout->channels; c++) {
		double p = 0;

		for (f = 0; f <= fsmix->block_size/2; f++) {
			seed = seed*1664525u + 1013904223u;
			p = remainder(p + step*((seed >> 16)/32767.5 - 1), 2*PI);
			fsmix->decorrelation[c][f] = p;
		}
	}
}

/*
 * init callback, called on every prepare: start from silence
 */
static int fs_init(snd_pcm_extplug_t *ext)
{
	snd_pcm_fsupmix_t *fsmix = (snd_pcm_fsupmix_t *)ext;
	unsigned int N = fsmix->block_size;
	unsigned int c;

	for (c = 0; c < MAX_INPUTS; c++)
		memset(fsmix->in[c], 0, N*sizeof(float));
	for (c = 0; c < fsmix->layout->channels; c++) {
		memset(fsmix->acc[c], 0, N*sizeof(float));
		memset(fsmix->out[c], 0, N*sizeof(float));
		memset(fsmix->delay[c], 0, MAX_DELAY*sizeof(float));
	}
	reset_stats(fsmix, &fsmix->steering_stats, fsmix->smoothing, ext->rate);
	reset_stats(fsmix, &fsmix->ambience_stats, AMBIENCE_TIME, ext->rate);
	set_decorrelation(fsmix, ext->rate);
	fsmix->delay_size = fmin(MAX_DELAY, fsmix->rear_delay*ext->rate/1000);
	fsmix->delay_pos = 0;
	memset(fsmix->active, 0, sizeof(fsmix->active));
	fsmix->fill = 0;
	fsmix->out_count = N/2;
	fsmix->out_read = 0;

	fsmix->lo_cut = fsmix->lfe_low*N/ext->rate;
	fsmix->hi_cut = fsmix->lfe_high*N/ext->rate;
	fsmix->main_scale = pow(10, fsmix->gain/20);
	fsmix->lfe_scale = pow(10, (fsmix->gain + fsmix->lfe_gain)/20);

	return 0;
}

static void fs_fftw_free(void *p)
{
	if (p)
		fftwf_free(p);
}

static void free_stats(struct fs_stats *s)
{
	free(s->ll);
	free(s->rr);
	free(s->re);
	free(s->im);
}

static int alloc_stats(struct fs_stats *s, unsigned int bins)
{
	s->ll = malloc(bins*sizeof(float));
	s->rr = malloc(bins*sizeof(float));
	s->re = malloc(bins*sizeof(float));
	s->im = malloc(bins*sizeof(float));
	return s->ll && s->rr && s->re && s->im;
}

static void fs_free(snd_pcm_fsupmix_t *fsmix)
{
	unsigned int c;

	if (fsmix->forward_l)
		fftwf_destroy_plan(fsmix->forward_l);
	if (fsmix->forward_r)
		fftwf_destroy_plan(fsmix->forward_r);
	if (fsmix->inverse)
		fftwf_destroy_plan(fsmix->inverse);
	fs_fftw_free(fsmix->wnd);
	fs_fftw_free(fsmix->lt);
	fs_fftw_free(fsmix->rt);
	fs_fftw_free(fsmix->dst);
	fs_fftw_free(fsmix->lf);
	fs_fftw_free(fsmix->rf);
	for (c = 0; c < MAX_INPUTS; c++)
		free(fsmix->in[c]);
	for (c = 0; c < FS_MAX_CHANNELS; c++) {
		fs_fftw_free(fsmix->signal[c]);
		free(fsmix->acc[c]);
		free(fsmix->out[c]);
		free(fsmix->decorrelation[c]);
		free(fsmix->delay[c]);
	}
	free_stats(&fsmix->steering_stats);
	free_stats(&fsmix->ambience_stats);
	free(fsmix);
}

static int fs_alloc(snd_pcm_fsupmix_t *fsmix)
{
	unsigned int N = fsmix->block_size, bins = N/2 + 1;
	unsigned int c, k;
	int ok;

	fsmix->wnd = fftwf_malloc(N*sizeof(float));
	fsmix->lt = fftwf_malloc(N*sizeof(float));
	fsmix->rt = fftwf_malloc(N*sizeof(float));
	fsmix->dst = fftwf_malloc(N*sizeof(float));
	fsmix->lf = fftwf_malloc(bins*sizeof(fftwf_complex));
	fsmix->rf = fftwf_malloc(bins*sizeof(fftwf_complex));
	ok = fsmix->wnd && fsmix->lt && fsmix->rt && fsmix->dst && fsmix->lf && fsmix->rf;
	for (c = 0; c < MAX_INPUTS; c++) {
		fsmix->in[c] = malloc(N*sizeof(float));
		ok = ok && fsmix->in[c];
	}
	for (c = 0; c < fsmix->layout->channels; c++) {
		fsmix->signal[c] = fftwf_malloc(bins*sizeof(fftwf_complex));
		fsmix->acc[c] = malloc(N*sizeof(float));
		fsmix->out[c] = malloc(N*sizeof(float));
		fsmix->decorrelation[c] = malloc(bins*sizeof(float));
		fsmix->delay[c] = malloc(MAX_DELAY*sizeof(float));
		ok = ok && fsmix->signal[c] && fsmix->acc[c] && fsmix->out[c];
		ok = ok && fsmix->decorrelation[c] && fsmix->delay[c];
	}
	ok = alloc_stats(&fsmix->steering_stats, bins) && ok;
	ok = alloc_stats(&fsmix->ambience_stats, bins) && ok;
	if (!ok)
		return -ENOMEM;

	// square root of hann, also normalizing the unscaled FFT round trip
	for (k = 0; k < N; k++)
		fsmix->wnd[k] = sqrt(0.5*(1 - cos(2*PI*k/N))/N);

	fsmix->forward_l = fftwf_plan_dft_r2c_1d(N, fsmix->lt, fsmix->lf, FFTW_ESTIMATE);
	fsmix->forward_r = fftwf_plan_dft_r2c_1d(N, fsmix->rt, fsmix->rf, FFTW_ESTIMATE);
	fsmix->inverse = fftwf_plan_dft_c2r_1d(N, fsmix->signal[0], fsmix->dst, FFTW_ESTIMATE);
	if (!fsmix->forward_l || !fsmix->forward_r || !fsmix->inverse)
		return -ENOMEM;

	fsmix->ring_mask = N - 1;
	return 0;
}


/*
 * close callback
 */
static int fs_close(snd_pcm_extplug_t *ext)
{
	fs_free((snd_pcm_fsupmix_t *)ext);
	return 0;
}

/*
 * channel map callbacks: describe the input, whatever the slave has
 */
static void fill_chmap(snd_pcm_chmap_t *map, unsigned int channels)
{
	map->channels = channels;
	memcpy(map->pos, input_chmap, channels*sizeof(input_chmap[0]));
}

static snd_pcm_chmap_query_t **fs_query_chmaps(snd_pcm_extplug_t *ext)
{
	unsigned int count = sizeof(input_counts)/sizeof(input_counts[0]), i;
	snd_pcm_chmap_query_t **maps = calloc(count + 1, sizeof(*maps));

	if (!maps)
		return NULL;
	for (i = 0; i < count; i++) {
		maps[i] = malloc(sizeof(*maps[i]) + input_counts[i]*sizeof(input_chmap[0]));
		if (!maps[i]) {
			snd_pcm_free_chmaps(maps);
			return NULL;
		}
		maps[i]->type = SND_CHMAP_TYPE_FIXED;
		fill_chmap(&maps[i]->map, input_counts[i]);
	}
	return maps;
}

static snd_pcm_chmap_t *fs_get_chmap(snd_pcm_extplug_t *ext)
{
	unsigned int channels = ext->channels == MAX_INPUTS ? MAX_INPUTS : 2;
	snd_pcm_chmap_t *map = malloc(sizeof(*map) + channels*sizeof(input_chmap[0]));

	if (map)
		fill_chmap(map, channels);
	return map;
}

static int fs_set_chmap(snd_pcm_extplug_t *ext, const snd_pcm_chmap_t *map)
{
	if (map->channels != ext->channels || memcmp(map->pos, input_chmap, map->channels*sizeof(input_chmap[0])))
		return -ENXIO;
	return 0;
}

/*
 * callback table
 */
static const snd_pcm_extplug_callback_t fs_callback = {
	.transfer = fs_transfer,
	.close = fs_close,
	.init = fs_init,
	.query_chmaps = fs_query_chmaps,
	.get_chmap = fs_get_chmap,
	.set_chmap = fs_set_chmap,
};


static const struct fs_layout *find_layout(const char *name)
{
	unsigned int i;

	for (i = 0; i < fs_layout_count; i++)
		if (strcmp(fs_layouts[i].name, name) == 0)
			return &fs_layouts[i];
	return NULL;
}

static int get_real(snd_config_t *n, const char *id, double min, double max, float *val)
{
	double v;

	if (snd_config_get_ireal(n, &v) < 0 || v < min || v > max) {
		SNDERR("%s must be a number between %g and %g", id, min, max);
		return -EINVAL;
	}
	*val = v;
	return 0;
}

static int parse_config(snd_pcm_fsupmix_t *fsmix, snd_config_t *conf, snd_config_t **sconf)
{
	static const char *const obsolete[] = {"center_width", "dimension", "adaption_rate", "linear_steering"};
	const struct {
		const char *id;
		double min, max;
		float *val;
	} reals[] = {
		{"circular_wrap", 0, 360, &fsmix->circular_wrap},
		{"shift", -1, 1, &fsmix->shift},
		{"depth", 0, 5, &fsmix->depth},
		{"focus", -1, 1, &fsmix->focus},
		{"front_separation", 0, 1.5, &fsmix->front_separation},
		{"rear_separation", 0, 1.5, &fsmix->rear_separation},
		{"lfe_low", 0, 150, &fsmix->lfe_low},
		{"lfe_high", 0, 150, &fsmix->lfe_high},
		{"gain", -30, 6, &fsmix->gain},
		{"lfe_gain", -30, 10, &fsmix->lfe_gain},
		{"center", 0, 2, &fsmix->center},
		{"smoothing", 0, 1000, &fsmix->smoothing},
		{"ambience", 0, 1, &fsmix->ambience},
		{"rear_delay", 0, 40, &fsmix->rear_delay},
	};
	snd_config_iterator_t i, next;
	long channels = 0;
	unsigned int r;

	snd_config_for_each(i, next, conf) {
		snd_config_t *n = snd_config_iterator_entry(i);
		const char *id;
		long val;
		int known = 0;

		if (snd_config_get_id(n, &id) < 0)
			continue;
		if (strcmp(id, "comment") == 0 || strcmp(id, "type") == 0 || strcmp(id, "hint") == 0)
			continue;
		if (strcmp(id, "slave") == 0) {
			*sconf = n;
			continue;
		}

		if (strcmp(id, "speakers") == 0) {
			const char *name;
			if (snd_config_get_string(n, &name) < 0 || !(fsmix->layout = find_layout(name))) {
				SNDERR("Unknown speakers layout");
				return -EINVAL;
			}
			continue;
		}
		if (strcmp(id, "channels") == 0) {
			if (snd_config_get_integer(n, &channels) < 0) {
				SNDERR("Invalid type for %s", id);
				return -EINVAL;
			}
			continue;
		}
		if (strcmp(id, "block_size") == 0) {
			if (snd_config_get_integer(n, &val) < 0 || val < 1024 || val > 16384 || (val & (val - 1))) {
				SNDERR("block_size must be a power of two between 1024 and 16384");
				return -EINVAL;
			}
			fsmix->block_size = val;
			continue;
		}
		if (strcmp(id, "phase_mode") == 0) {
			if (snd_config_get_integer(n, &val) < 0 || val < 0 || val > 3) {
				SNDERR("phase_mode must be between 0 and 3");
				return -EINVAL;
			}
			fsmix->phase_mode = val;
			continue;
		}
		if (strcmp(id, "format") == 0) {
			const char *name;
			snd_pcm_format_t format;
			if (snd_config_get_string(n, &name) < 0
			    || ((format = snd_pcm_format_value(name)) != SND_PCM_FORMAT_S16 && format != SND_PCM_FORMAT_S32)) {
				SNDERR("format must be S16_LE or S32_LE");
				return -EINVAL;
			}
			fsmix->output_format = format;
			continue;
		}
		if (strcmp(id, "bass_redirection") == 0) {
			int b = snd_config_get_bool(n);
			if (b < 0) {
				SNDERR("Invalid type for %s", id);
				return -EINVAL;
			}
			fsmix->bass_redirection = b;
			continue;
		}

		for (r = 0; r < sizeof(reals)/sizeof(reals[0]) && !known; r++) {
			if (strcmp(id, reals[r].id) == 0) {
				if (get_real(n, id, reals[r].min, reals[r].max, reals[r].val) < 0)
					return -EINVAL;
				known = 1;
			}
		}
		for (r = 0; r < sizeof(obsolete)/sizeof(obsolete[0]) && !known; r++) {
			if (strcmp(id, obsolete[r]) == 0) {
				SNDERR("%s is no longer supported, ignoring it", id);
				known = 1;
			}
		}
		if (known)
			continue;

		SNDERR("Unknown field %s", id);
		return -EINVAL;
	}

	if (!*sconf) {
		SNDERR("No slave configuration for freesurround pcm");
		return -EINVAL;
	}
	if (channels && channels != fsmix->layout->channels) {
		SNDERR("channels must be %u for speakers %s", fsmix->layout->channels, fsmix->layout->name);
		return -EINVAL;
	}
	if (fsmix->lfe_low > fsmix->lfe_high) {
		SNDERR("lfe_low must not be above lfe_high");
		return -EINVAL;
	}
	return 0;
}


/*
 * Main entry point
 */
SND_PCM_PLUGIN_DEFINE_FUNC(freesurround)
{
	snd_pcm_fsupmix_t *fsmix;
	snd_config_t *sconf = NULL;
	int err;

	if (stream != SND_PCM_STREAM_PLAYBACK) {
		SNDERR("freesurround is only for playback");
		return -EINVAL;
	}

	fsmix = calloc(1, sizeof(*fsmix));
	if (!fsmix) {
		SNDERR("cannot allocate");
		return -ENOMEM;
	}

	fsmix->layout = find_layout("5.1");
	fsmix->block_size = 4096;
	fsmix->output_format = SND_PCM_FORMAT_S16;
	fsmix->circular_wrap = 90;
	fsmix->depth = 1;
	fsmix->front_separation = 1;
	fsmix->rear_separation = 1;
	fsmix->bass_redirection = 1;
	fsmix->lfe_low = 40;
	fsmix->lfe_high = 90;
	fsmix->gain = -3;
	fsmix->center = 1;

	err = parse_config(fsmix, conf, &sconf);
	if (err < 0)
		goto error;

	set_phase_mode(fsmix);
	set_channel_roles(fsmix);
	set_input_mix(fsmix);
	set_output_slots(fsmix);

	err = fs_alloc(fsmix);
	if (err < 0) {
		SNDERR("cannot allocate");
		goto error;
	}

	fsmix->ext.version = SND_PCM_EXTPLUG_VERSION;
	fsmix->ext.name = "FreeSurround upmix plugin";
	fsmix->ext.callback = &fs_callback;
	fsmix->ext.private_data = fsmix;

	err = snd_pcm_extplug_create(&fsmix->ext, name, root, sconf, stream, mode);
	if (err < 0)
		goto error;

	snd_pcm_extplug_set_param_list(&fsmix->ext, SND_PCM_EXTPLUG_HW_CHANNELS,
				       sizeof(input_counts)/sizeof(input_counts[0]), input_counts);
	snd_pcm_extplug_set_slave_param(&fsmix->ext, SND_PCM_EXTPLUG_HW_CHANNELS, fsmix->layout->channels);
	snd_pcm_extplug_set_param_list(&fsmix->ext, SND_PCM_EXTPLUG_HW_FORMAT,
				       sizeof(input_formats)/sizeof(input_formats[0]), input_formats);
	snd_pcm_extplug_set_slave_param(&fsmix->ext, SND_PCM_EXTPLUG_HW_FORMAT, fsmix->output_format);

	*pcmp = fsmix->ext.pcm;
	return 0;

error:
	fs_free(fsmix);
	return err;
}

SND_PCM_PLUGIN_SYMBOL(freesurround);
