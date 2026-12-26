#include "stdafx.h"
#include "Generator.h"
#include "lodepng.h"
#include <boost/program_options.hpp>
#include <boost/lexical_cast.hpp>
namespace po = boost::program_options;

int main(int ac, char* av[])
{
  Frame frame = home;
  int size;
  int imagesToGenerate;
  int candidates;
  int depth;
  int smoothing;
  int threads;
  int generation;
  string style, colors, kindName;
  float vividness = -1; // each seed has its own

  po::options_description desc("generator options");
  desc.add_options()
    ("help", "show some help")
    ("n", po::value<int>(&imagesToGenerate)->default_value(1), "number of images to generate")
    ("c", po::value<int>(&candidates)->default_value(0), "candidates to choose each image from (1 = no choosing); by default 32, 20 for older formulas, or 128 for generation 1")
    ("d", po::value<int>(&depth)->default_value(6), "most levels in a formula; simple ones are more common")
    ("z", po::value<int>(&size)->default_value(512), "size of the image; if the frame is not square, of its longer side")
    ("a", po::value<int>(&smoothing)->default_value(3), "smoothing: samples per pixel in each direction (1 = off, fastest)")
    ("f", po::value<vector<float>>()->multitoken(), "frame (xmin xmax ymin ymax) in which to generate")
    ("kind", po::value<string>(&kindName)->default_value(""), "waves, mirror, kaleidoscope, spirals, older, grids, cells, tiles, shapes, flow, weave or mixed (the default); with --s, the kind the seed was made for (by default waves)")
    ("gen", po::value<int>(&generation), "generation of the generator: 1 (one pattern all over), 2 (scenes) or 3 (other older formulas); by default 3, but with --s it is the first that had the kind, 1 or 2, as for all seeds noted without it")
    ("style", po::value<string>(&style)->default_value("smooth"), "smooth (continuous fades) or flat (bands of colour)")
    ("colors", po::value<string>(&colors), "1, 2 or 3 hues, or many (palettes of five colours); by default it varies with the seed, mostly 1")
    ("vivid", po::value<float>(&vividness), "colour strength, 0 (muted) to 1 (vivid); by default it varies with the seed")
    ("s", po::value<unsigned int>(), "rng seed; draws exactly that image")
    ("vary", po::value<vector<string>>()->multitoken(), "with --s: seed and amount (0 to 1) of a variation; several pairs are applied in order. shapes:, colors: or both: before the amount says what changes, as in: 7 colors:0.25")
    ("t", po::value<int>(&threads), "number of threads (default: all cores)");

  po::variables_map vm;
  try
  {
    po::store(po::parse_command_line(ac, av, desc, 
      po::command_line_style::unix_style ^ po::command_line_style::allow_short), vm);
    po::notify(vm);
  } 
  catch (const std::exception& e)
  {
    cout << "Cannot parse command-line arguments: " << e.what() << endl;
    return 1;
  }

  if (vm.count("help"))
  {
    cout << desc << endl;
    return 1;
  }

  if (size < 1 || candidates < 0 || smoothing < 1 || depth < 1)
  {
    cout << "--z, --c, --a and --d must be at least 1" << endl;
    return 1;
  }
  if (vm.count("c") && !vm["c"].defaulted() && candidates < 1)
  {
    cout << "--c must be at least 1" << endl;
    return 1;
  }

  if (style != "smooth" && style != "flat")
  {
    cout << "--style must be smooth or flat" << endl;
    return 1;
  }

  if (vm.count("vivid") && !(vividness >= 0 && vividness <= 1))
  {
    cout << "--vivid must be from 0 to 1" << endl;
    return 1;
  }
  if (vm.count("colors") && colors != "1" && colors != "2" && colors != "3" && colors != "many")
  {
    cout << "--colors must be 1, 2, 3 or many" << endl;
    return 1;
  }
  if (kindName.empty()) kindName = vm.count("s") ? "waves" : "mixed";
  const int kindIndex = find(kindNames, kindNames + kindCount, kindName) - kindNames;
  if (kindIndex == kindCount && (kindName != "mixed" || vm.count("s")))
  {
    cout << "--kind must be waves, mirror, kaleidoscope, spirals, older, grids, cells, tiles, shapes, flow or weave, or mixed without --s" << endl;
    return 1;
  }
  // A seed that was noted without a generation is of the first one that had its kind, now and in future.
  const bool newKind = kindIndex >= firstKindCount && kindIndex < kindCount;
  if (!vm.count("gen")) generation = !vm.count("s") ? newestGeneration : newKind ? 2 : 1;
  if (generation < 1 || generation > newestGeneration || (generation == 1 && newKind))
  {
    cout << "--gen must be 1, 2 or 3; 1 has only the kinds from waves to grids" << endl;
    return 1;
  }
  const Look look = { style == "smooth", vividness, colors.empty() ? -1 : colors == "many" ? 0 : colors[0] - '0' };

#ifdef _OPENMP
  if (vm.count("t")) omp_set_num_threads(std::max(1, threads));
#endif

  if (vm.count("f"))
  {
    auto vals = vm["f"].as<vector<float>>();
    if (vals.size() != 4)
    {
      cout << "--f needs four numbers: xmin xmax ymin ymax" << endl;
      return 1;
    }
    frame = { vals[0], vals[1], vals[2], vals[3] };
    if (!(frame.xmin < frame.xmax && frame.ymin < frame.ymax))
    {
      cout << "--f needs xmin < xmax and ymin < ymax" << endl;
      return 1;
    }
  }

  vector<Variation> variations;
  if (vm.count("vary"))
  {
    const auto vals = vm["vary"].as<vector<string>>();
    bool valid = vm.count("s") && vals.size() % 2 == 0;
    try
    {
      for (size_t k = 0; valid && k < vals.size(); k += 2)
      {
        string amount = vals[k + 1], change = changeNames[0];
        const size_t colon = amount.find(':');
        if (colon != string::npos)
        {
          change = amount.substr(0, colon);
          amount = amount.substr(colon + 1);
        }
        const int index = find(changeNames, changeNames + changeCount, change) - changeNames;
        valid = index < changeCount;
        if (valid) variations.push_back({ boost::lexical_cast<unsigned int>(vals[k]), boost::lexical_cast<float>(amount), (Change)index });
      }
    }
    catch (const boost::bad_lexical_cast&) { valid = false; }
    if (!valid)
    {
      cout << "--vary needs --s and pairs: seed amount, or seed and shapes:amount, colors:amount or both:amount" << endl;
      return 1;
    }
  }

  random_device rd;
  vector<vector<float>> chosen; // what the pictures of this run look like
  const bool fixedSeed = vm.count("s") > 0;
  if (fixedSeed) imagesToGenerate = 1; // the same seed always gives the same image

  while (imagesToGenerate > 0)
  {
    Recipe recipe = { 0, depth, look, kindIndex < kindCount ? (Kind)kindIndex : mixedKind(rd, generation), variations, generation };
    recipe.seed = fixedSeed ? vm["s"].as<unsigned int>() : chooseSeed(rd, candidates ? candidates : usualCandidates(recipe.kind, generation), recipe, frame, chosen);
    const unsigned int seed = recipe.seed;
    const Picture picture = recipe.Draw();
    if (!picture.Valid())
    {
      if (!fixedSeed) continue; // every candidate failed, so draw new ones
      cout << "Seed " << seed << " doesn't produce an image" << endl;
      return 1;
    }

    cout << endl << "Render started with seed " << seed << " (" << kindNames[(int)recipe.kind] << ", generation " << generation << ")" << endl;
    cout << picture.Formula() << endl;
    auto score = picture.Score(frame);
    cout << "score: " << score.total << " (cells " << score.cells << ", order " << score.order << ", stripes " << score.stripes << ", turning " << score.turning << ", sizes " << score.sizes
      << ", detail " << score.detail << ", unevenness " << score.unevenness << ", roughness " << score.roughness
      << ", largest colour " << score.largestBand << ", empty " << score.empty << ", flaws " << score.flaws << ")" << endl;

    const auto pixels = pixelsFor(frame, size);
    auto image = render(picture, frame, pixels.first, pixels.second, smoothing);
    auto filename = to_string(seed) + ".png";
    unsigned int error = lodepng_encode24_file(filename.c_str(), image.data(), pixels.first, pixels.second);
    if (error)
    {
      cout << "Cannot save " << filename << ": " << lodepng_error_text(error) << endl;
      return 1;
    }
    cout << "Image written to " << filename << endl;
    cout << "The same again: --gen " << generation << " --kind " << kindNames[(int)recipe.kind] << " --d " << depth << " --s " << seed << ", and the same options for colours" << endl;
    --imagesToGenerate;
  }

  return 0;
}
