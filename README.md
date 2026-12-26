# Image Generator

A generator of abstract images. It builds random scenes out of mathematical patterns (waves, cells, tiles, overlapping shapes, flowing lines, weaves), evaluates them at every pixel, colours the result and saves it as a PNG of any size.

![A contact sheet of 24 new images in the desktop app](docs/images/contact-sheet.jpg)

Every image comes from a single random number, its *seed*. The picture is a formula, not a grid of pixels, so it can be zoomed, moved, reshaped and drawn again at any resolution. For each image the program draws small versions of several random pictures, leaves out the bad ones and picks one that differs from those before it.

There are two programs, built from the same C++ code:

- **Image Generator**, a desktop app made with Qt, for browsing, exploring and saving images
- **`ImageGenerator`**, a command line, for making images in bulk or drawing a known one again

## Contents

- [Build and run](#build-and-run)
- [The desktop app](#the-desktop-app)
- [Patterns](#patterns)
- [The command line](#the-command-line)
- [How it works](#how-it-works)
- [What is in the repository](#what-is-in-the-repository)

## Build and run

You need:

- CMake 3.16 or later
- a compiler for C++14, or C++20 for the desktop app
- Boost, with `program_options`
- optionally OpenMP, to use all processor cores; without it the generator runs on one
- optionally Qt 6 (Widgets), for the desktop app; without it only the command line is built

On a Mac with [Homebrew](https://brew.sh):

```sh
brew install cmake boost libomp qtbase
```

Then, from the root of the repository:

```sh
cmake -S src -B build
cmake --build build
```

Start the desktop app:

```sh
open "build/Image Generator.app"
```

Or make three images on the command line, which saves them in the current directory:

```sh
./build/ImageGenerator --n 3
```

The current version is developed and tested on macOS with Apple clang. It hasn't been tried on Linux or Windows.

## The desktop app

### Contact sheet

The app opens with a contact sheet of new images, shown above. Choose how many you want (up to 300), the pattern, the number of colours and the style, then press **Generate** for a new sheet. The slider on the right changes the size of the tiles. A new sheet replaces the one before, so save what you want to keep.

### Looking at an image

Click a tile to open it. The formula is drawn again whenever you zoom or move, so the edges stay sharp.

![An image opened from the contact sheet](docs/images/image.jpg)

| Action | How |
|---|---|
| Move | Drag, two fingers on a trackpad, or the arrow keys |
| Zoom, from 0.1 to 100 times | Mouse wheel, pinch, double click, `+` and `-` |
| Show the whole image again | `0` or **Whole image** |
| Previous or next image of the sheet | `Cmd+[` and `Cmd+]` |
| Make another image of the same kind | `Cmd+N` or **New image** |
| Explore variations | `Cmd+E` or **Explore** |
| Save | `Cmd+S` or **Save…** |
| Back | `Esc` |

`Cmd+G` generates a new contact sheet.

### Exploring variations

**Explore** makes a sheet of variations of the open image, with the original first. You choose what varies (shapes, colours or both) and how far the changes go (small, medium or large).

![Variations of one image, with changed shapes and colours](docs/images/explore.jpg)

With **Only colours**, the shapes stay as they are:

![The same image in other colours](docs/images/explore-colours.jpg)

A variation can be opened, saved and explored in turn. **Back to image** returns to the picture you started from and drops the variations.

### Saving

<img src="docs/images/save-dialog.jpg" width="330" align="right" alt="The save dialog with a 16:9 preview">

Images are saved as PNG in the shape of the window or in a common ratio (1:1, 5:4, 4:3, 3:2, 16:10, 16:9 or 21:9), upright too, with 1024 to 8192 pixels on the longer side.

The preview shows what will be in the file, and you can drag and zoom it. The image is drawn for the chosen shape, never stretched.

A saved file also holds its own recipe: a PNG text entry named `ImageGenerator` with the command-line options that draw the same picture again. Add `--z` with the size you want.

<br clear="right">

## Patterns

Choose a pattern in the app or with `--kind`. It sets the main pattern of the scene. Everything else is free, so images of one kind can look very different, and other patterns often appear beside the main one.

| | | | |
|:---:|:---:|:---:|:---:|
| ![waves](docs/images/kind-waves.jpg)<br>`waves` | ![mirror](docs/images/kind-mirror.jpg)<br>`mirror` | ![kaleidoscope](docs/images/kind-kaleidoscope.jpg)<br>`kaleidoscope` | ![spirals](docs/images/kind-spirals.jpg)<br>`spirals` |
| ![older](docs/images/kind-older.jpg)<br>`older` | ![grids](docs/images/kind-grids.jpg)<br>`grids` | ![cells](docs/images/kind-cells.jpg)<br>`cells` | ![tiles](docs/images/kind-tiles.jpg)<br>`tiles` |
| ![shapes](docs/images/kind-shapes.jpg)<br>`shapes` | ![flow](docs/images/kind-flow.jpg)<br>`flow` | ![weave](docs/images/kind-weave.jpg)<br>`weave` | ![flat style](docs/images/style-flat.jpg)<br>`--style flat` |

| Kind | Name in the app | Main pattern |
|---|---|---|
| `waves` | Waves | Waves that cross and bend each other |
| `mirror` | Mirrored tiles | Any pattern, in a plane of mirrored tiles |
| `kaleidoscope` | Kaleidoscope | Any pattern, in mirrored wedges around a centre |
| `spirals` | Spirals and rays | Any pattern, turned into rays, rings and spirals |
| `older` | Older formulas | Random formulas, each from its own random set of functions |
| `grids` | Grids | A lattice of cells or tiles |
| `cells` | Cells | Cells, regular or irregular |
| `tiles` | Tiles | Tiles with motifs such as arcs, stripes and dots |
| `shapes` | Overlapping shapes | Many shapes on top of each other |
| `flow` | Flowing lines | Labyrinths, spots, ridges and other flowing lines |
| `weave` | Weaves | Bands that pass over and under each other |

The last picture of the table is the kaleidoscope above it in the *flat* style: bands of colour instead of continuous fades. Most images use shades of a single hue, and some use two or three.

## The command line

Each image is written to `<seed>.png` in the current directory. The program also prints the options that draw the picture again.

```sh
# ten images of any kind, 1024 pixels wide
./build/ImageGenerator --n 10 --z 1024

# spirals in flat bands of two strong colours
./build/ImageGenerator --kind spirals --style flat --colors 2 --vivid 1

# one of the pictures shown above, in 4K and 16:9
./build/ImageGenerator --gen 3 --kind older --s 2624815125 --z 3840 --f -8 8 -4.5 4.5
```

All options need two dashes.

| Option | Meaning | Default |
|---|---|---|
| `--n` | Number of images | 1 |
| `--z` | Size in pixels, of the longer side if the frame is not square | 512 |
| `--kind` | A pattern from the list above, or `mixed` | `mixed`; `waves` with `--s` |
| `--colors` | `1`, `2` or `3` hues, or `many` for palettes of five colours | varies, mostly 1 |
| `--style` | `smooth` or `flat` | `smooth` |
| `--vivid` | Strength of the colours, from 0 (muted) to 1 (vivid) | varies |
| `--s` | Seed: draws exactly that picture | random |
| `--gen` | Version of the generator that the seed belongs to: 1, 2 or 3 | 3 for new images; with `--s`, see below |
| `--f` | Frame: `xmin xmax ymin ymax`, the part of the plane to draw | `-6 6 -6 6` |
| `--vary` | With `--s`, variations to apply: pairs of a seed and an amount, such as `7 colors:0.25` | none |
| `--c` | Number of candidates that each image is chosen from; 1 turns choosing off | 32, or 20 for `older` |
| `--d` | Most levels in a formula | 6 |
| `--a` | Smoothing: samples per pixel in each direction; 1 turns it off | 3 |
| `--t` | Number of threads | all cores |
| `--help` | Lists the options | |

### Drawing a picture again

The same seed gives the same picture only with the same `--gen`, `--kind`, `--d` and colour options, so keep the whole line that the program prints. With another `--f` you see another part of the same picture, and with another `--z` the same part at another size.

The generator has changed over time, and `--gen` keeps older pictures alive:

- **1**: one pattern all over the image; only the kinds from `waves` to `grids`
- **2**: scenes of several patterns, and the kinds from `cells` to `weave`
- **3**: scenes, with a new random set of functions for the `older` formulas of every picture

With `--s` and no `--gen`, the program uses the first version that had the kind.

## How it works

1. **Fields.** Each pattern is a function that gives a value for every point of the plane. Some are trees of random functions, others are built from cells, tiles, shapes, flows or woven bands.
2. **Spaces.** Before a field is evaluated, the plane itself may be changed: mirrored, folded into wedges, wrapped around one or more centres, seen through a lens, laid out as a floor with a horizon, bent or swirled.
3. **Drawing.** The values are drawn as fades, steps, thin lines, hatching, dots, relief with light from one side, or cut paper with shadows.
4. **Arrangement.** One pattern may fill the image, or several share it: halves, bands, patches, blocks, rings, sectors, a figure on a ground.
5. **Colour.** Shades of one to three hues are made in the OKLab colour space, so that the steps between them look even.
6. **Choosing.** Small versions of several candidates are checked for empty areas, noise, weak contrast and the like. Among those that are left, chance decides, with a preference for pictures unlike the ones before.

The `older` formulas show the idea best. For each picture the program draws a small vocabulary from 91 functions of one, two or three values, then builds a random formula from it. Every function accepts any input, stays within fixed limits and has no jumps, so they can be combined freely. Detail that would be finer than a pixel fades to a plain tone instead of turning to noise.

## What is in the repository

| Path | What |
|---|---|
| `src/ImageGenerator.cpp` | The command line |
| `src/app/` | The desktop app: contact sheet, image view, save dialog, background threads |
| `src/Generator.h` | What both programs share: choosing and drawing pictures |
| `src/Picture.h`, `src/Scene.h` | Everything a seed stands for, and how a scene is put together |
| `src/Fields.h`, `src/Space.h` | The patterns, and the spaces they lie in |
| `src/SmoothFunctions.h`, `src/Vocabulary.h` | The 91 functions, and the random formulas made of them |
| `src/RandomFunction.hpp`, `src/SheetPattern.h`, `src/functions.h` | The formulas of the first version, some of them still in use |
| `src/PaletteColoring.h` | Colours |
| `src/Scoring.h` | What counts as a bad picture, and how alike two pictures are |
| `include/lodepng/` | [LodePNG](https://lodev.org/lodepng/) by Lode Vandevenne, under its own licence |
| `docs/images/` | The pictures in this file |

The first versions of this project, from 2013 to 2015, are in the git history.

### Credits

- PNG files are written with [LodePNG](https://lodev.org/lodepng/) by Lode Vandevenne.
- Colours are mixed in [OKLab](https://bottosson.github.io/posts/oklab/) by Björn Ottosson.
- The fast sine and cosine use polynomials from the [Cephes library](https://www.netlib.org/cephes/) by Stephen L. Moshier.
- Random numbers for cells and tiles are mixed with constants from [xxHash](https://github.com/Cyan4973/xxHash) and Chris Wellons' [hash-prospector](https://github.com/skeeto/hash-prospector).
