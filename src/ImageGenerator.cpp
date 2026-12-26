#include "stdafx.h"
#include "Picture.h"
namespace po = boost::program_options;

inline uint8_t toByte(float linear)
{
  float c = linear <= .0031308f ? 12.92f * linear : 1.055f * powf(linear, 1 / 2.4f) - .055f;
  return (uint8_t)(255 * c + .5f);
}

// smoothing is the number of samples per pixel in each direction
vector<uint8_t> render(const Picture& picture, int size, int smoothing)
{
  vector<uint8_t> image((size_t)size * size * 3);
  const float step = 1.f / (size * smoothing);

  #pragma omp parallel for schedule(dynamic)
  for (int j = 0; j < size; ++j)
  {
    for (int i = 0; i < size; ++i)
    {
      float sum[3] = {};
      for (int v = 0; v < smoothing; ++v)
      {
        for (int u = 0; u < smoothing; ++u)
        {
          float r, g, b;
          picture.Color((i * smoothing + u + .5f) * step, (j * smoothing + v + .5f) * step, r, g, b);
          sum[0] += r;
          sum[1] += g;
          sum[2] += b;
        }
      }
      size_t k = ((size_t)j * size + i) * 3;
      for (int c = 0; c < 3; ++c)
        image[k + c] = toByte(sum[c] / (smoothing * smoothing));
    }
  }
  return image;
}

// draws small versions of several random pictures and returns the seed of the best one
unsigned int chooseSeed(random_device& rd, int candidates, int depth, const Frame& frame)
{
  vector<unsigned int> seeds(candidates);
  for (auto& s : seeds) s = rd();
  vector<float> scores(candidates, -numeric_limits<float>::infinity());

  #pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < candidates; ++i)
  {
    Picture picture(seeds[i], depth, frame);
    if (picture.Valid()) scores[i] = picture.Score().total;
  }
  return seeds[max_element(scores.begin(), scores.end()) - scores.begin()];
}

int main(int ac, char* av[])
{
  Frame frame = { -6.f, 6.f, -6.f, 6.f };
  int size;
  int imagesToGenerate;
  int candidates;
  int depth;
  int smoothing;
  int threads;

  po::options_description desc("generator options");
  desc.add_options()
    ("help", "show some help")
    ("n", po::value<int>(&imagesToGenerate)->default_value(1), "number of images to generate")
    ("c", po::value<int>(&candidates)->default_value(32), "candidates to choose each image from (1 = no choosing)")
    ("d", po::value<int>(&depth)->default_value(6), "function depth")
    ("z", po::value<int>(&size)->default_value(512), "size of image to generate (w/h)")
    ("a", po::value<int>(&smoothing)->default_value(3), "smoothing: samples per pixel in each direction (1 = off, fastest)")
    ("f", po::value<vector<float>>()->multitoken(), "frame (xmin xmax ymin ymax) in which to generate")
    ("s", po::value<unsigned int>(), "rng seed; draws exactly that image")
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

  if (size < 1 || candidates < 1 || smoothing < 1 || depth < 1)
  {
    cout << "--z, --c, --a and --d must be at least 1" << endl;
    return 1;
  }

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
  }

  random_device rd;
  const bool fixedSeed = vm.count("s") > 0;
  if (fixedSeed) imagesToGenerate = 1; // the same seed always gives the same image

  while (imagesToGenerate > 0)
  {
    unsigned int seed = fixedSeed ? vm["s"].as<unsigned int>() : chooseSeed(rd, candidates, depth, frame);
    Picture picture(seed, depth, frame);
    if (!picture.Valid())
    {
      if (!fixedSeed) continue; // every candidate failed, so draw new ones
      cout << "Seed " << seed << " doesn't produce an image" << endl;
      return 1;
    }

    cout << endl << "Render started with seed " << seed << endl;
    cout << picture.Formula() << endl;
    auto score = picture.Score();
    cout << "score: " << score.total << " (elements " << score.elements << ", specks " << score.specks
      << ", repetition " << score.repetition << ", largest colour " << score.largestBand << ")" << endl;

    auto image = render(picture, size, smoothing);
    auto filename = to_string(seed) + ".png";
    unsigned int error = lodepng_encode24_file(filename.c_str(), image.data(), size, size);
    if (error)
    {
      cout << "Cannot save " << filename << ": " << lodepng_error_text(error) << endl;
      return 1;
    }
    cout << "Image written to " << filename << endl;
    --imagesToGenerate;
  }

  return 0;
}
