# FreeSurround ALSA plugin

Real-time stereo to surround upmixer for ALSA.

The best upmixing plugin I've found, which originally was made by Michel Cailhol, but I updated and upgraded it using Claude and fixed bunch of issues.

- Upmixes 2.0 to anything from 2.1 to 16.1
- Keeps real channels in 2.1, 3.1, 4.0 and 4.1 and only creates the missing ones
- Sends reverb and room sound to the rears, keeps vocals and instruments in front
- Decodes Dolby Surround / Pro Logic II style matrix audio
- 16 bit, 32 bit and float input, 16 or 32 bit output
- About 85 ms latency at 48 kHz

## Why not the built-in upmixers?

They apply the same fixed mix to the whole signal. This plugin splits the sound into frequencies and places each one separately.

| | Rears | Center | LFE |
|---|---|---|---|
| ALSA `upmix` | copy of the fronts, optional delay | L+R | L+R, not filtered |
| Kodi stereo upmix | copy of the fronts | L+R | L+R, not filtered |
| PipeWire `psd` | L-R, delay, optional phase shift | L+R, optional lowpass | L+R with a lowpass, off by default |
| **This plugin** | room sound and sounds encoded as rear | what left and right share, taken out of them | bass, taken out of the other speakers |

- Vocals stay in front, while ALSA and Kodi also play them behind you
- Rear effects in Dolby Surround material come from the rears, not from the fronts too
- Sounds are moved between speakers, not added on top, so the overall level stays even

The price is about 85 ms of latency and more CPU use. If you need low latency, use one of the others.

## Install

Needs alsa-lib, fftw (`fftw3f`) and pkg-config.

```
make
sudo make install
```

## Use

In `~/.asoundrc` or `/etc/asound.conf`:

```
pcm.upmix {
    type freesurround
    slave.pcm "surround51"
    phase_mode 3
    ambience 0.4
    center 0.5
    rear_delay 15
}
```

- The slave must accept the output format and channel count.
- Use `plug:upmix` for apps that can't send 48 kHz or the formats above.
- For 2.1 to 4.1 sources, send 6 channels (FL FR RL RR FC LFE) and leave the missing ones silent.

## Options

| Option | Range | Default | |
|---|---|---|---|
| `speakers` | see below | `5.1` | output layout |
| `channels` | | | optional, must match the layout |
| `format` | `S16_LE`, `S32_LE` | `S16_LE` | output format |
| `ambience` | 0..1 | 0 | share of the room sound sent to the rears, 0 = off |
| `center` | 0..2 | 1 | lower = wider vocals, higher = more in the center speaker |
| `rear_delay` | 0..40 ms | 0 | keeps the front image in front |
| `phase_mode` | 0..3 | 0 | rear phase shift: 0 none, 1 right 180°, 2 left 180°, 3 ∓90° |
| `shift` | -1..1 | 0 | moves everything back (+) or forward (-) |
| `depth` | 0..5 | 1 | stretches the sound towards the back |
| `focus` | -1..1 | 0 | more localized (+) or more diffuse (-) |
| `circular_wrap` | 0..360° | 90 | width of the front stage |
| `front_separation`, `rear_separation` | 0..1.5 | 1 | left/right separation |
| `smoothing` | 0..1000 ms | 0 | steadier steering, unused when `ambience` is on |
| `bass_redirection` | on/off | on | moves bass from the other speakers to LFE |
| `lfe_low`, `lfe_high` | 0..150 Hz | 40, 90 | crossover range, all bass below `lfe_low` goes to LFE |
| `gain` | -30..6 dB | -3 | output level, higher values can clip |
| `lfe_gain` | -30..10 dB | 0 | level of the redirected bass |
| `block_size` | 1024..16384 | 4096 | power of two, smaller = less latency and precision |

## Layouts

| `speakers` | Output channel order |
|---|---|
| `2.1` | FL FR LFE |
| `3.1` | FL FR FC LFE |
| `4.1` | FL FR BL BR LFE |
| `5.1`, `5.1-legacy` | FL FR BL BR FC LFE |
| `5.1-front` | FL FR FC LFE FCL FCR |
| `6.1` | FL FR FC LFE SL SR BC |
| `7.1` | FL FR BL BR FC LFE SL SR |
| `7.1-panorama` | FL FR FC LFE SL SR FCL FCR |
| `7.1-tricenter` | FL FR BL BR FC LFE FCL FCR |
| `8.1` | FL FR BL BR FC LFE SL SR BC |
| `9.1` | FL FR BL BR FC LFE SL SR FCL FCR |
| `9.1-panorama` | FL FR FC LFE SL SR FCL FCR SFL SFR |
| `11.1` | FL FR FC LFE SL SR FCL FCR SFL SFR SBL SBR |
| `13.1` | FL FR BL BR FC LFE SL SR FCL FCR SFL SFR SBL SBR |
| `16.1` | FL FR BL BR FC LFE SL SR FCL FCR BC SFL SFR SBL SBR BCL BCR |

## Credits

- Christian Kothe: FreeSurround decoder and speaker tables (2007-2010)
- Michel Cailhol: [original ALSA plugin](http://www.micosphere.free.fr) (2009)
- Case: [foo_dsp_fsurround](https://foobar.hyv.fi/?view=foo_dsp_fsurround), the source of the decoder version used here

## License

GPL-2.0-or-later, see [COPYING](COPYING).
