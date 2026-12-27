/*
 * VFS495 swipe assembly.
 *
 * On its way over the sensor a finger rests, crawls, jerks and speeds up, so its speed is
 * measured at every moment, in two steps:
 *
 * 1. The main line's picture changes as the finger moves. How long it takes to change as much
 *    as it does over MOVED_PX of travel gives a rough speed; under a resting finger it hardly
 *    changes, however long one waits.
 * 2. Laid out by that speed, the lines become rows an even distance apart. There the aux line
 *    shows every patch of skin about LINE_DISTANCE ahead of the main line, whatever the finger's
 *    speed was. Where the patches really match corrects the speed, and shows that a finger
 *    passed and in which direction.
 *
 * The image is made of the main line's near-raw pixels, averaged into rows one pixel apart. The
 * filters reproduce SciPy's defaults (uniform_filter1d in "reflect" mode, median_filter in
 * "nearest" mode), as in the first version, a port of research/quality/assemble.py.
 */
#define G_LOG_DOMAIN "vfs495-assemble"

#include "vfs495-assemble.h"

#include <math.h>
#include <string.h>

#define AUX_START          200
#define AUX_WIDTH          64
#define LINE_DISTANCE      8.0         /* aux-to-main distance in pixels, calibrated */
#define HIGHPASS_BOX       9
#define EPS                1e-6

/* ---- SciPy-compatible 1-D filters ------------------------------------------------------ */

/* index into [0, n) with SciPy "reflect" (half-sample symmetric) boundaries */
static int
reflect (int i, int n)
{
  if (n == 1)
    return 0;
  while (i < 0 || i >= n)
    {
      if (i < 0)
        i = -i - 1;
      if (i >= n)
        i = 2 * n - i - 1;
    }
  return i;
}

/* uniform_filter1d(x, size) with origin 0: window [i - size/2, i + size - 1 - size/2] */
static void
box_filter (const double *x, double *out, int n, int size)
{
  int left = size / 2;
  int right = size - 1 - left;

  for (int i = 0; i < n; i++)
    {
      double s = 0;
      for (int k = -left; k <= right; k++)
        s += x[reflect (i + k, n)];
      out[i] = s / size;
    }
}

static int
cmp_double (const void *a, const void *b)
{
  double x = *(const double *) a, y = *(const double *) b;

  return (x > y) - (x < y);
}

/* numpy.median */
static double
median (const double *x, int n)
{
  g_autofree double *s = g_memdup2 (x, n * sizeof (double));

  qsort (s, n, sizeof (double), cmp_double);
  return n % 2 ? s[n / 2] : 0.5 * (s[n / 2 - 1] + s[n / 2]);
}

/* numpy.percentile, linear interpolation */
static double
percentile (const double *x, int n, double q)
{
  g_autofree double *s = g_memdup2 (x, n * sizeof (double));
  double pos = q / 100.0 * (n - 1);
  int lo = (int) floor (pos);
  int hi = MIN (lo + 1, n - 1);

  qsort (s, n, sizeof (double), cmp_double);
  return s[lo] + (s[hi] - s[lo]) * (pos - lo);
}

/* median_filter(x, size) with "nearest" boundaries */
static void
median_filter (const double *x, double *out, int n, int size)
{
  g_autofree double *win = g_new (double, size);
  int half = size / 2;

  for (int i = 0; i < n; i++)
    {
      for (int k = -half; k < size - half; k++)
        win[k + half] = x[CLAMP (i + k, 0, n - 1)];
      qsort (win, size, sizeof (double), cmp_double);
      out[i] = win[half];
    }
}

/* numpy.interp for sorted xp, holding the end values outside */
static double
interp (double x, const double *xp, const double *fp, int n)
{
  int lo = 0, hi = n - 1;

  if (x <= xp[0])
    return fp[0];
  if (x >= xp[n - 1])
    return fp[n - 1];
  while (hi - lo > 1)
    {
      int mid = (lo + hi) / 2;
      if (xp[mid] <= x)
        lo = mid;
      else
        hi = mid;
    }
  return fp[lo] + (fp[hi] - fp[lo]) * (x - xp[lo]) / (xp[hi] - xp[lo]);
}

/* ---- image helpers (row-major, n rows x w columns, double) ----------------------------- */

/* x - column mean, then minus a HIGHPASS_BOX-wide horizontal moving average */
static double *
highpass (const double *x, int n, int w)
{
  double *out = g_new (double, (gsize) n * w);
  g_autofree double *mean = g_new0 (double, w);
  g_autofree double *row = g_new (double, w);
  g_autofree double *smooth = g_new (double, w);

  for (int r = 0; r < n; r++)
    for (int c = 0; c < w; c++)
      mean[c] += x[(gsize) r * w + c];
  for (int c = 0; c < w; c++)
    mean[c] /= n;
  for (int r = 0; r < n; r++)
    {
      for (int c = 0; c < w; c++)
        row[c] = x[(gsize) r * w + c] - mean[c];
      box_filter (row, smooth, w, HIGHPASS_BOX);
      for (int c = 0; c < w; c++)
        out[(gsize) r * w + c] = row[c] - smooth[c];
    }
  return out;
}

static double *
column (const double *x, int n, int w, int c)
{
  double *col = g_new (double, n);

  for (int r = 0; r < n; r++)
    col[r] = x[(gsize) r * w + c];
  return col;
}

static double
stddev (const double *x, int n)
{
  double m = 0, v = 0;

  for (int i = 0; i < n; i++)
    m += x[i];
  m /= n;
  for (int i = 0; i < n; i++)
    v += (x[i] - m) * (x[i] - m);
  return sqrt (v / n);
}

/* Columns whose response differs strongly from their neighbours (dead or hot pixels). Averaged
 * rows have little noise, so standing out from it is not enough: 30% more or less is. */
static int
bad_columns (const double *hp, int n, int w, gboolean *bad)
{
  g_autofree double *col_std = g_new (double, w);
  g_autofree double *ref = g_new (double, w);
  g_autofree double *absdev = g_new (double, w);
  g_autofree double *nb = g_new0 (double, w);
  double mad, nb_med;
  int count = 0;

  for (int c = 0; c < w; c++)
    {
      g_autofree double *col = column (hp, n, w, c);
      col_std[c] = stddev (col, n);
    }
  median_filter (col_std, ref, w, 7);
  for (int c = 0; c < w; c++)
    absdev[c] = fabs (col_std[c] - ref[c]);
  mad = median (absdev, w) * 1.4826 + EPS;

  for (int c = 1; c < w - 1; c++)
    {
      double ma = 0, mb = 0, dot = 0, na = 0, nbn = 0;
      for (int r = 0; r < n; r++)
        {
          ma += hp[(gsize) r * w + c];
          mb += (hp[(gsize) r * w + c - 1] + hp[(gsize) r * w + c + 1]) / 2;
        }
      ma /= n;
      mb /= n;
      for (int r = 0; r < n; r++)
        {
          double a = hp[(gsize) r * w + c] - ma;
          double b = (hp[(gsize) r * w + c - 1] + hp[(gsize) r * w + c + 1]) / 2 - mb;
          dot += a * b;
          na += a * a;
          nbn += b * b;
        }
      nb[c] = dot / (sqrt (na) * sqrt (nbn) + EPS);
    }
  nb[0] = nb[1];
  nb[w - 1] = nb[w - 2];
  nb_med = median (nb, w);

  for (int c = 0; c < w; c++)
    {
      bad[c] = (absdev[c] / mad > 6.0 && absdev[c] > 0.3 * ref[c]) || nb[c] < nb_med - 0.6;
      count += bad[c];
    }
  return count;
}

/* Replace bad columns by interpolating from the nearest good ones, row by row. */
static void
repair_columns (double *x, int n, int w, const gboolean *bad)
{
  g_autofree double *xp = g_new (double, w);
  g_autofree double *fp = g_new (double, w);
  int ngood = 0;

  for (int c = 0; c < w; c++)
    if (!bad[c])
      xp[ngood++] = c;
  if (ngood == w || ngood < 2)
    return;
  for (int r = 0; r < n; r++)
    {
      double *row = x + (gsize) r * w;
      for (int k = 0; k < ngood; k++)
        fp[k] = row[(int) xp[k]];
      for (int c = 0; c < w; c++)
        if (bad[c])
          row[c] = interp (c, xp, fp, ngood);
    }
}

/* ---- the lines with a finger ------------------------------------------------------------- */

#define REGION_BLOCK       16          /* lines looked at together */
#define REGION_TAIL        400         /* the last lines show the sensor without a finger */
#define REGION_LEVEL       8.0         /* a finger changes the pixels by more than this */
#define REGION_CONTRAST    10.0        /* ridges differ from their surroundings by more than this */

/*
 * Lines [*lo, *hi) have a finger on the sensor: they differ from the last ones, taken after it
 * had left. A finger still there at the end counts for as long as it moved; one that never moved
 * is told from an empty sensor (*lo = *hi) by its ridges. *noise is the variance of a pixel.
 */
static void
finger_region (const guint8 *lines, int n, int *lo, int *hi, double *noise)
{
  const int w = VFS495_MAIN_WIDTH, tail = MIN (n / 4, REGION_TAIL), blocks = n / REGION_BLOCK;
  g_autofree double *level = g_new0 (double, w);
  g_autofree double *smooth = g_new (double, w);
  g_autofree double *away = g_new0 (double, blocks);
  g_autofree double *jitter = g_new0 (double, blocks);
  double limit, contrast = 0;

  for (int t = n - tail; t < n; t++)
    for (int c = 0; c < w; c++)
      level[c] += (double) lines[(gsize) t * VFS495_LINE_WIDTH + c] / tail;
  for (int b = 0; b < blocks; b++)
    {
      const guint8 *line = lines + (gsize) b * REGION_BLOCK * VFS495_LINE_WIDTH;
      int sum[VFS495_MAIN_WIDTH] = { 0 };

      for (int t = 0; t < REGION_BLOCK; t++, line += VFS495_LINE_WIDTH)
        {
          int shared = 0, square = 0;

          for (int c = 0; c < w; c++)
            sum[c] += line[c];
          if (t == REGION_BLOCK - 1)
            break;
          for (int c = 0; c < w; c++)
            {
              int d = line[c + VFS495_LINE_WIDTH] - line[c];

              shared += d;
              square += d * d;
            }
          jitter[b] += (square - (double) shared * shared / w) / (2.0 * w * (REGION_BLOCK - 1));
        }
      for (int c = 0; c < w; c++)
        away[b] += fabs ((double) sum[c] / REGION_BLOCK - level[c]) / w;
    }
  *noise = MAX (1.0, percentile (jitter, blocks, 10));

  limit = MAX (REGION_LEVEL, 0.2 * percentile (away, blocks, 95));
  *lo = *hi = 0;
  for (int b = 0; b < blocks; b++)
    if (away[b] > limit)
      {
        if (*hi == 0)
          *lo = b * REGION_BLOCK;
        *hi = (b + 1) * REGION_BLOCK;
      }
  if (*hi > 0)
    return;
  box_filter (level, smooth, w, HIGHPASS_BOX);
  for (int c = 0; c < w; c++)
    contrast += fabs (level[c] - smooth[c]) / w;
  if (contrast > REGION_CONTRAST)
    *hi = n;
}

/* ---- rough speed: how fast the main line's picture changes ------------------------------- */

typedef struct
{
  const guint8 *first;     /* the finger's lines, in the order of a forward swipe ... */
  gssize        stride;    /* ... and bytes from one to the next, negative if it went backwards */
  int           n;
  double       *speed;     /* pixels of travel from each line to the next */
  double       *row;       /* the line's place among the rows laid out last */
} Swipe;

#define READING            4           /* lines per speed reading */
#define SPANS              19
#define MOVED              0.35        /* share of the difference between unrelated lines ... */
#define MOVED_PX           1.41        /* ... that this much travel makes, calibrated */
#define UNRELATED          0.85        /* of the greatest difference seen nearby */
#define MIN_UNRELATED      6.0         /* times the noise */

static const int spans[SPANS] = { 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768 };

/*
 * For every reading and span: the mean squared difference between two blocks of lines that far
 * apart, each half as long, averaged over as long a time and less the part noise has in it; -1
 * if the swipe is too short for the span. What all columns share is interference, not ridges,
 * and does not count.
 */
static float *
picture_changes (const Swipe *s, double noise, int readings)
{
  const int w = VFS495_MAIN_WIDTH;
  g_autofree gint32 *sums = g_new0 (gint32, (gsize) (s->n + 1) * w);    /* of all lines before */
  g_autofree double *total = g_new0 (double, readings + 1);
  float *out = g_new (float, (gsize) readings * SPANS);

  for (int t = 0; t < s->n; t++)
    {
      const guint8 *line = s->first + t * s->stride;
      const gint32 *before = sums + (gsize) t * w;
      gint32 *after = sums + (gsize) (t + 1) * w;

      for (int c = 0; c < w; c++)
        after[c] = before[c] + line[c];
    }
  for (int k = 0; k < SPANS; k++)
    {
      const int span = spans[k], block = MAX (1, span / 2), last = s->n - span - block;
      const int each = span < READING ? 1 : READING;    /* short spans use every line */
      const int half = MAX (1, (span + READING) / (2 * READING));

      for (int i = 0; i < readings && last >= 0; i++)
        {
          double sum = 0;
          int count = 0;

          for (int t = i * READING; t < (i + 1) * READING; t += each, count++)
            {
              const gint32 *a = sums + (gsize) CLAMP (t - (span + block) / 2, 0, last) * w;
              const gint32 *b = a + (gsize) block * w, *c = a + (gsize) span * w, *d = c + (gsize) block * w;
              float shared = 0, square = 0;

              for (int x = 0; x < w; x++)
                {
                  float diff = (float) ((d[x] - c[x]) - (b[x] - a[x]));

                  shared += diff;
                  square += diff * diff;
                }
              sum += (square - shared * shared / w) / ((double) block * block * w);
            }
          total[i + 1] = total[i] + sum / count;
        }
      for (int i = 0; i < readings; i++)
        {
          int a = MAX (0, i - half), b = MIN (readings, i + half + 1);

          out[(gsize) i * SPANS + k] = last < 0 ? -1 :
                                       (float) MAX (0, (total[b] - total[a]) / (b - a) - 2 * noise / block);
        }
    }
  return out;
}

static void
rough_speed (Swipe *s, double noise)
{
  const int readings = MAX (1, s->n / READING);
  g_autofree float *change = picture_changes (s, noise, readings);
  g_autofree double *most = g_new0 (double, readings);
  g_autofree double *moving = g_new (double, readings);
  g_autofree double *v = g_new0 (double, readings);
  double top, usual;
  int n = 0;

  /* unrelated lines, one or more ridges apart, differ as much as lines ever do; how much depends
   * on how well this part of the finger touches the sensor */
  for (int i = 0; i < readings; i++)
    for (int k = 0; k < SPANS; k++)
      most[i] = MAX (most[i], change[(gsize) i * SPANS + k]);
  top = percentile (most, readings, 99);
  for (int i = 0; i < readings; i++)
    if (most[i] >= 0.3 * top)
      moving[n++] = most[i];
  usual = percentile (moving, n, 75);

  for (int i = 0; i < readings; i++)
    {
      const float *e = change + (gsize) i * SPANS;
      double unrelated = UNRELATED * CLAMP (most[i], 0.4 * usual, 1.5 * usual);
      double shorter = 0, before = 0;

      unrelated = MAX (unrelated, MIN_UNRELATED * noise);
      /* the time in which the picture changed by MOVED_PX of travel; if it never did, the finger
       * all but rests, and the longest span tells best how much it crept */
      for (int k = 0; k < SPANS && e[k] >= 0; k++)
        {
          double moved = sqrt (e[k] / unrelated / MOVED);

          if (moved >= 1)
            {
              v[i] = MOVED_PX / (shorter + (1 - before) / (moved - before) * (spans[k] - shorter));
              break;
            }
          before = moved;
          shorter = spans[k];
          v[i] = MOVED_PX * moved / spans[k];
        }
    }
  for (int t = 0; t < s->n; t++)
    {
      double at = (t + 0.5) / READING - 0.5;
      int i = CLAMP ((int) floor (at), 0, readings - 1), next = MIN (readings - 1, i + 1);
      double f = CLAMP (at - i, 0, 1);

      s->speed[t] = v[i] * (1 - f) + v[next] * f;
    }
}

/* ---- rows an even distance apart ----------------------------------------------------------- */

#define MAX_TRAVEL         2000.0      /* pixels; a finger has about 600 */
#define RIDGE_SPAN         9.0         /* pixels, about one ridge and valley */

/* each line's place among rows step pixels apart, by the speeds; returns the whole travel */
static double
place_lines (Swipe *s, double step)
{
  double y = 0;

  for (int t = 0; t < s->n; t++)
    {
      s->row[t] = y / step;
      y += s->speed[t];
    }
  return y;
}

/* The lines laid out into those rows, VFS495_LINE_WIDTH wide: the mean of the lines at each row,
 * interpolated where the finger skipped one. NULL if it travelled further than any swipe. */
static float *
lay_out (Swipe *s, double step, int *n_rows)
{
  const int w = VFS495_LINE_WIDTH;
  const double travel = place_lines (s, step);
  g_autofree int *count = NULL;
  float *rows;
  int n, filled = -1;

  if (travel > MAX_TRAVEL)
    return NULL;
  n = (int) (travel / step) + 1;
  rows = g_new0 (float, (gsize) n * w);
  count = g_new0 (int, n);
  for (int t = 0; t < s->n; t++)
    {
      int r = MIN ((int) (s->row[t] + 0.5), n - 1);
      const guint8 *line = s->first + t * s->stride;
      float *row = rows + (gsize) r * w;

      for (int c = 0; c < w; c++)
        row[c] += line[c];
      count[r]++;
    }
  for (int r = 0; r < n; r++)
    {
      float *row = rows + (gsize) r * w;

      if (count[r] == 0)
        continue;
      for (int c = 0; c < w; c++)
        row[c] /= count[r];
      for (int q = filled + 1; filled >= 0 && q < r; q++)
        {
          const float *before = rows + (gsize) filled * w;
          float *between = rows + (gsize) q * w, f = (float) (q - filled) / (r - filled);

          for (int c = 0; c < w; c++)
            between[c] = (1 - f) * before[c] + f * row[c];
        }
      filled = r;
    }
  *n_rows = n;
  return rows;
}

/*
 * Keep of the rows what tells the two lines' distance: ridges that change along the finger.
 * Every column loses its own level and what stays the same over two ridges around a row (a
 * resting finger, ridges along the swipe), all of them what the main line's columns share
 * (interference, which the aux line picks up too). live[] lists the aux columns that respond,
 * *n_live is their number: on some sensors many are stuck. Returns the share of the main line's
 * columns that carry ridges, 1 if the finger moved too little to tell.
 */
static double
filter_rows (float *rows, int n, double step, int live[AUX_WIDTH], int *n_live)
{
  const int w = VFS495_LINE_WIDTH, m = VFS495_MAIN_WIDTH, half = (int) (RIDGE_SPAN / step);
  g_autofree double *spread = g_new (double, w);
  g_autofree double *shared = g_new0 (double, n);
  g_autofree double *run = g_new0 (double, w);
  g_autofree float *copy = NULL;
  double both = 0, main_only = EPS, high, usual;
  int covered = 0, count = 0;

  for (int c = 0; c < w; c++)
    {
      double sum = 0, square = 0;

      for (int r = 0; r < n; r++)
        sum += rows[(gsize) r * w + c];
      for (int r = 0; r < n; r++)
        {
          double d = rows[(gsize) r * w + c] - sum / n;

          square += d * d;
          rows[(gsize) r * w + c] = (float) (c < AUX_START ? d : -d);    /* the aux line is inverted */
        }
      spread[c] = sqrt (square / n);
    }
  high = percentile (spread, m, 90);
  usual = median (spread, m);
  for (int c = 0; c < m; c++)
    covered += spread[c] > 0.35 * high;
  *n_live = 0;
  for (int k = 0; k < AUX_WIDTH; k++)
    if (spread[AUX_START + k] > 0.25 * usual)
      live[(*n_live)++] = k;

  for (int r = 0; r < n; r++)
    {
      const float *row = rows + (gsize) r * w;

      for (int c = 0; c < m; c++)
        shared[r] += row[c] / m;
      for (int j = 0; j < *n_live; j++)
        both += shared[r] * row[AUX_START + live[j]] / *n_live;
      main_only += shared[r] * shared[r];
    }
  for (int r = 0; r < n; r++)
    for (int c = 0; c < w; c++)
      rows[(gsize) r * w + c] -= (float) (c < AUX_START ? shared[r] : shared[r] * both / main_only);

  copy = g_memdup2 (rows, (gsize) n * w * sizeof (float));
  for (int r = -half; r < n; r++)
    {
      if (r + half < n)
        {
          for (int c = 0; c < w; c++)
            run[c] += copy[(gsize) (r + half) * w + c];
          count++;
        }
      if (r - half > 0)
        {
          for (int c = 0; c < w; c++)
            run[c] -= copy[(gsize) (r - half - 1) * w + c];
          count--;
        }
      for (int c = 0; r >= 0 && c < w; c++)
        rows[(gsize) r * w + c] -= (float) (run[c] / count);
    }
  return n * step < RIDGE_SPAN ? 1 : (double) covered / m;
}

/* ---- the distance between the two lines, row by row ---------------------------------------- */

#define FIRST_OFFSET       58          /* main column under aux column 0: at least, ... */
#define LAST_OFFSET        79          /* ... at most ... */
#define USUAL_OFFSET       68          /* ... and usually */
#define MAX_OFFSETS        24          /* room for all, a multiple of 8 */
#define MIN_LIVE           8           /* aux columns */
#define MIN_VARIANCE       60.0        /* per pixel; patches with less are more noise than ridge */
#define LAG_STEP_COST      0.05f       /* the lag seldom changes from row to row ... */
#define OFFSET_STEP_COST   0.15f       /* ... and the offset less often */
#define LAG_COST           0.15        /* a lag near the expected one is likelier */
#define OFFSET_COST        0.00125
#define MATCHED            0.4         /* correlation of patches that show the same skin */

typedef struct
{
  double step;             /* pixels between rows */
  int    half;             /* a patch reaches this many rows either side of its middle */
  int    first_lag, last_lag;
  int    first_offset, last_offset;
} Search;

typedef struct
{
  double *lag;             /* rows after which the main line shows what the aux line shows here */
  double *match;           /* the correlation of the two */
  int    *offset;
  double  score;           /* mean of match, less the costs above */
} Track;

static void
track_clear (Track *t)
{
  g_clear_pointer (&t->lag, g_free);
  g_clear_pointer (&t->match, g_free);
  g_clear_pointer (&t->offset, g_free);
}

G_DEFINE_AUTO_CLEANUP_CLEAR_FUNC (Track, track_clear)

typedef float Eight __attribute__ ((vector_size (32), aligned (4), may_alias));

/* The correlation of the aux patch around every row with the main patch at every offset and lag,
 * as [row][offset][lag]; 0 where less than half a patch has a partner. first_row and stride
 * (in rows) walk the rows forwards or backwards. */
static float *
match_patches (const float *first_row, gssize stride, int n, const int *live, int n_live, const Search *s)
{
  enum { SPAN = AUX_WIDTH + MAX_OFFSETS };
  const int lags = s->last_lag - s->first_lag + 1, offsets = s->last_offset - s->first_offset + 1;
  const int eights = (offsets + 7) / 8, wide = eights * 8;
  g_autofree float *aux = g_new (float, (gsize) n * n_live);
  g_autofree float *under = g_new (float, (gsize) n * SPAN);
  g_autofree float *products = g_new (float, (gsize) n * wide);
  /* sums over all rows before, of pixels and of their squares */
  g_autofree double *a1 = g_new0 (double, n + 1);
  g_autofree double *a2 = g_new0 (double, n + 1);
  g_autofree double *m1 = g_new0 (double, (gsize) (n + 1) * offsets);
  g_autofree double *m2 = g_new0 (double, (gsize) (n + 1) * offsets);
  float *out = g_new0 (float, (gsize) n * offsets * lags);

  for (int r = 0; r < n; r++)
    {
      const float *row = first_row + r * stride * VFS495_LINE_WIDTH;
      float *m = memcpy (under + (gsize) r * SPAN, row + s->first_offset, SPAN * sizeof (float));

      a1[r + 1] = a1[r];
      a2[r + 1] = a2[r];
      for (int j = 0; j < n_live; j++)
        {
          float a = aux[(gsize) r * n_live + j] = row[AUX_START + live[j]];

          a1[r + 1] += a;
          a2[r + 1] += a * a;
        }
      for (int o = 0; o < offsets; o++)
        {
          gsize i = (gsize) r * offsets + o;
          double sum = 0, square = 0;

          for (int j = 0; j < n_live; j++)
            {
              sum += m[o + live[j]];
              square += m[o + live[j]] * m[o + live[j]];
            }
          m1[i + offsets] = m1[i] + sum;
          m2[i + offsets] = m2[i] + square;
        }
    }
  for (int l = 0; l < lags; l++)
    {
      const int lag = s->first_lag + l, pairs = n - lag;
      double sum[MAX_OFFSETS] = { 0 };

      for (int r = 0; r < pairs; r++)
        {
          const float *a = aux + (gsize) r * n_live, *m = under + (gsize) (r + lag) * SPAN;
          Eight p[MAX_OFFSETS / 8] = { { 0 } };

          for (int j = 0; j < n_live; j++)
            for (int k = 0; k < eights; k++)
              p[k] += a[j] * *(const Eight *) (m + live[j] + 8 * k);
          memcpy (products + (gsize) r * wide, p, wide * sizeof (float));
        }
      for (int r = -s->half; r < pairs; r++)
        {
          const int from = MAX (0, r - s->half), to = MIN (pairs, r + s->half + 1);
          const double pixels = (double) (to - from) * n_live;
          double a, va;

          if (r + s->half < pairs)
            for (int o = 0; o < offsets; o++)
              sum[o] += products[(gsize) (r + s->half) * wide + o];
          if (r - s->half > 0)
            for (int o = 0; o < offsets; o++)
              sum[o] -= products[(gsize) (r - s->half - 1) * wide + o];
          if (r < 0 || to - from <= s->half)
            continue;
          a = a1[to] - a1[from];
          va = a2[to] - a2[from] - a * a / pixels + pixels * MIN_VARIANCE;
          for (int o = 0; o < offsets; o++)
            {
              const gsize i = (gsize) (from + lag) * offsets + o, j = (gsize) (to + lag) * offsets + o;
              double m = m1[j] - m1[i], vm = m2[j] - m2[i] - m * m / pixels + pixels * MIN_VARIANCE;

              out[((gsize) r * offsets + o) * lags + l] = (float) ((sum[o] - a * m / pixels) / sqrt (va * vm));
            }
        }
    }
  return out;
}

/* Follow the best match from row to row: the path through the lags and offsets with the highest
 * sum of correlations, less the costs above. Its score tells how well the rows fit a swipe in this
 * direction. */
static void
track_rows (const float *first_row, gssize stride, int n, const int *live, int n_live, const Search *s, Track *t)
{
  const int lags = s->last_lag - s->first_lag + 1, offsets = s->last_offset - s->first_offset + 1;
  const int states = lags * offsets;
  const double usual = LINE_DISTANCE / s->step;
  g_autofree float *match = NULL;
  g_autofree float *sum = g_new0 (float, states);
  g_autofree float *moved = g_new (float, states);     /* sum after a change of lag */
  g_autofree float *cost = g_new (float, states);
  g_autofree gint8 *lag_from = g_new (gint8, states);  /* and what that change was */
  g_autofree gint8 *from = g_new (gint8, (gsize) n * states);
  int best = 0;

  track_clear (t);
  t->lag = g_new (double, n);
  t->match = g_new0 (double, n);
  t->offset = g_new0 (int, n);
  t->score = 0;
  for (int r = 0; r < n; r++)
    t->lag[r] = usual;
  if (n_live < MIN_LIVE || n <= s->half)
    return;

  match = match_patches (first_row, stride, n, live, n_live, s);
  for (int o = 0; o < offsets; o++)
    for (int l = 0; l < lags; l++)
      cost[o * lags + l] = (float) (LAG_COST * pow (log ((s->first_lag + l) / usual), 2) +
                                    OFFSET_COST * pow (s->first_offset + o - USUAL_OFFSET, 2));
  for (int r = 0; r < n; r++)
    {
      const float *here = match + (gsize) r * states;
      gint8 *came = from + (gsize) r * states;

      for (int i = 0; i < states; i++)
        {
          moved[i] = sum[i];
          lag_from[i] = 0;
        }
      for (int o = 0; o < offsets; o++)
        for (int i = o * lags; i < (o + 1) * lags; i++)
          {
            if (i > o * lags && sum[i - 1] - LAG_STEP_COST > moved[i])
              {
                moved[i] = sum[i - 1] - LAG_STEP_COST;
                lag_from[i] = -1;
              }
            if (i < (o + 1) * lags - 1 && sum[i + 1] - LAG_STEP_COST > moved[i])
              {
                moved[i] = sum[i + 1] - LAG_STEP_COST;
                lag_from[i] = 1;
              }
          }
      for (int i = 0; i < states; i++)
        {
          float top = moved[i];
          int o_from = 0;

          if (i >= lags && moved[i - lags] - OFFSET_STEP_COST > top)
            {
              top = moved[i - lags] - OFFSET_STEP_COST;
              o_from = -1;
            }
          if (i < states - lags && moved[i + lags] - OFFSET_STEP_COST > top)
            {
              top = moved[i + lags] - OFFSET_STEP_COST;
              o_from = 1;
            }
          sum[i] = top + MAX (0, here[i]) - cost[i];
          came[i] = (gint8) (3 * (o_from + 1) + lag_from[i + o_from * lags] + 1);
        }
    }
  for (int i = 1; i < states; i++)
    if (sum[i] > sum[best])
      best = i;
  t->score = sum[best] / n;
  for (int r = n - 1, i = best; r >= 0; r--)
    {
      const float *here = match + (gsize) r * states;
      const int l = i % lags, step = from[(gsize) r * states + i];

      t->match[r] = here[i];
      t->offset[r] = s->first_offset + i / lags;
      t->lag[r] = s->first_lag + l;
      if (l > 0 && l < lags - 1)
        {
          double left = here[i - 1], right = here[i + 1], bend = left - 2 * here[i] + right;

          if (bend < -EPS)
            t->lag[r] += CLAMP (0.5 * (left - right) / bend, -0.5, 0.5);
        }
      i += (step / 3 - 1) * lags + step % 3 - 1;
    }
}

/* ---- the swipe ------------------------------------------------------------------------------ */

#define SMOOTH_PX          6.0         /* corrections are averaged over about this much finger */
#define PRINT_GAP          30          /* pixels without a match that do not end the print */
#define REST_SPEED         0.01        /* pixels per line: no swipe at this speed would ever end */
#define FAST_SPEED         1.0         /* pixels per line: less than 8 lines between the two */

/* Scale the speeds so that the two lines lie LINE_DISTANCE apart everywhere: by the lags found,
 * averaged along the finger and carried on through places without a match. */
static void
correct_speed (Swipe *s, const Track *t, int n, double step)
{
  const double usual = LINE_DISTANCE / step, keep = exp (-step / SMOOTH_PX);
  g_autofree double *weight = g_new0 (double, n);
  g_autofree double *lag = g_new0 (double, n);
  g_autofree double *weight_before = g_new (double, n);
  g_autofree double *lag_before = g_new (double, n);
  double w = 1e-9, l = 1e-9 * usual;

  for (int r = 0; r < n; r++)
    if (t->match[r] >= MATCHED)
      {
        /* the lag tells the distance from here to the matching row: it belongs to the middle */
        int middle = MIN (n - 1, (int) (r + t->lag[r] / 2));
        double square = t->match[r] * t->match[r];

        weight[middle] += square;
        lag[middle] += square * t->lag[r];
      }
  for (int r = 0; r < n; r++)
    {
      weight_before[r] = w = w * keep + weight[r];
      lag_before[r] = l = l * keep + lag[r];
    }
  w = 1e-9;
  l = 1e-9 * usual;
  for (int r = n - 1; r >= 0; r--)
    {
      double mean = (lag_before[r] + l * keep) / (weight_before[r] + w * keep);

      w = w * keep + weight[r];
      l = l * keep + lag[r];
      lag[r] = mean;
    }
  for (int i = 0; i < s->n; i++)
    s->speed[i] *= usual / lag[MIN (n - 1, (int) s->row[i])];
}

/* The print is the longest stretch of rows [*from, *to] in which the finger's motion is
 * confirmed: by the aux line where a patch begins, and by the main line where it ends. */
static void
print_rows (const Track *t, int n, const Search *s, int *from, int *to)
{
  const int margin = s->half / 2, gap = (int) (PRINT_GAP / s->step);
  int first = 0, last = -1;

  *from = 0;
  *to = -1;
  for (int r = 0; r < n; r++)
    {
      int a = MAX (0, r - margin), b = MIN (n - 1, (int) (r + t->lag[r]) + margin);

      if (t->match[r] < MATCHED)
        continue;
      if (last < 0 || a > last + gap)
        first = a;
      last = MAX (last, b);
      if (last - first > *to - *from)
        {
          *from = first;
          *to = last;
        }
    }
}

/* what the finger did, for vfs495_swipe_verdict and for the logs */
static void
measure_region (const Swipe *s, const Track *t, int n, Vfs495AssembleInfo *info)
{
  g_autofree double *lags = g_new (double, s->n);
  int still = 0, fast = 0, moving = 0;

  for (int i = 0; i < s->n; i++)
    {
      gboolean rests = s->speed[i] < REST_SPEED;

      still += rests;
      if (t->match[MIN (n - 1, (int) s->row[i])] < MATCHED)
        continue;
      info->trusted++;
      fast += s->speed[i] > FAST_SPEED;
      if (!rests)
        lags[moving++] = LINE_DISTANCE / s->speed[i];
    }
  info->still_fraction = (double) still / s->n;
  info->confident = (double) info->trusted / s->n;
  info->fast = (double) fast / MAX (1, info->trusted);
  info->median_lag = moving ? median (lags, moving) : 0;
}

/* Evenly spaced rows: lines are averaged into their nearest row, empty rows interpolated. */
static double *
resample (const double *img, int n, int w, const double *y, int *rows_out)
{
  int rows = (int) floor (y[n - 1] + 0.5) + 1;
  double *out = g_new0 (double, (gsize) rows * w);
  g_autofree double *cnt = g_new0 (double, rows);
  g_autofree double *xp = g_new (double, rows);
  g_autofree double *fp = g_new (double, rows);
  int nfilled = 0;

  for (int t = 0; t < n; t++)
    {
      int b = CLAMP ((int) floor (y[t] + 0.5), 0, rows - 1);
      for (int c = 0; c < w; c++)
        out[(gsize) b * w + c] += img[(gsize) t * w + c];
      cnt[b] += 1;
    }
  for (int r = 0; r < rows; r++)
    if (cnt[r] > 0)
      {
        for (int c = 0; c < w; c++)
          out[(gsize) r * w + c] /= cnt[r];
        xp[nfilled++] = r;
      }
  for (int c = 0; c < w; c++)
    {
      for (int k = 0; k < nfilled; k++)
        fp[k] = out[(gsize) xp[k] * w + c];
      for (int r = 0; r < rows; r++)
        if (cnt[r] == 0)
          out[(gsize) r * w + c] = interp (r, xp, fp, nfilled);
    }
  *rows_out = rows;
  return out;
}

/* The image: near-raw pixels in even rows, with each column's offset and spread corrected. */
static guint8 *
draw (const Swipe *s, int first, int last, Vfs495AssembleInfo *info)
{
  const int n = last - first, w = VFS495_MAIN_WIDTH;
  g_autofree double *lines = g_new (double, (gsize) n * w);
  g_autofree double *y = g_new0 (double, n);
  g_autofree double *img = NULL;
  g_autofree double *hp = NULL;
  g_autofree gboolean *bad = g_new0 (gboolean, w);
  g_autofree double *spread = g_new (double, w);
  double spread_med, lo_p, hi_p;
  guint8 *u8;
  int rows;

  for (int t = 0; t < n; t++)
    {
      const guint8 *line = s->first + (first + t) * s->stride;

      for (int c = 0; c < w; c++)
        lines[(gsize) t * w + c] = line[c];
      if (t > 0)
        y[t] = y[t - 1] + s->speed[first + t - 1];
    }
  img = resample (lines, n, w, y, &rows);
  hp = highpass (img, rows, w);
  info->bad_columns = bad_columns (hp, rows, w, bad);
  repair_columns (img, rows, w, bad);

  /* from rows, not lines: where the finger rested counts no more than any other place */
  for (int c = 0; c < w; c++)
    {
      g_autofree double *col = column (img, rows, w, c);
      double med = median (col, rows);

      for (int r = 0; r < rows; r++)
        {
          img[(gsize) r * w + c] = col[r] - med;
          col[r] = fabs (col[r] - med);
        }
      spread[c] = median (col, rows) + 1e-3;
    }
  spread_med = median (spread, w);
  for (int r = 0; r < rows; r++)
    for (int c = 0; c < w; c++)
      img[(gsize) r * w + c] /= spread[c] / spread_med;

  lo_p = percentile (img, rows * w, 1);
  hi_p = percentile (img, rows * w, 99);
  u8 = g_new (guint8, (gsize) rows * w);
  for (gsize i = 0; i < (gsize) rows * w; i++)
    u8[i] = (guint8) CLAMP ((img[i] - lo_p) / (hi_p - lo_p + EPS) * 255.0, 0, 255);
  info->rows = rows;
  return u8;
}

/* the finger went backwards over the sensor: take the lines from the last to the first */
static void
turn_round (Swipe *s)
{
  s->first += (s->n - 1) * s->stride;
  s->stride = -s->stride;
  for (int t = 0; t < s->n / 2; t++)
    {
      double v = s->speed[t];

      s->speed[t] = s->speed[s->n - 1 - t];
      s->speed[s->n - 1 - t] = v;
    }
}

/* the finger's speed over time, in pixels per 100 lines (1/30 s), for the debug log */
static char *
describe_speed (const Swipe *s)
{
  const int parts = MIN (24, s->n);
  GString *out = g_string_new (NULL);

  for (int p = 0; p < parts; p++)
    {
      const int from = (int) ((gint64) s->n * p / parts), to = (int) ((gint64) s->n * (p + 1) / parts);
      double sum = 0;

      for (int t = from; t < to; t++)
        sum += s->speed[t];
      g_string_append_printf (out, " %.0f", 100 * sum / (to - from));
    }
  return g_string_free (out, FALSE);
}

guint8 *
vfs495_assemble (const guint8 *lines, int n, Vfs495AssembleInfo *info, GError **error)
{
  const Search coarse = { 0.5, 12, 5, 45, FIRST_OFFSET, LAST_OFFSET };
  Search fine = { 0.25, 24, 20, 46, FIRST_OFFSET, LAST_OFFSET };
  g_auto(Track) forward = { 0 };
  g_auto(Track) backward = { 0 };
  Track *track = &forward;
  g_autofree double *speed = NULL;
  g_autofree double *row = NULL;
  g_autofree float *rows = NULL;
  g_autofree char *speeds = NULL;
  int live[AUX_WIDTH], n_live, n_rows, lo, hi, from, to;
  int low = LAST_OFFSET, high = FIRST_OFFSET, first = -1, last = -1;
  double noise;
  guint8 *image;
  Swipe s;

  memset (info, 0, sizeof *info);
  if (n < 100)
    {
      g_set_error_literal (error, G_IO_ERROR, G_IO_ERROR_FAILED, "swipe too short");
      return NULL;
    }
  finger_region (lines, n, &lo, &hi, &noise);
  if (lo == hi)
    {
      g_set_error_literal (error, G_IO_ERROR, G_IO_ERROR_FAILED, "no finger on the sensor");
      return NULL;
    }
  info->region_lines = hi - lo;
  info->coverage = 1;
  speed = g_new (double, hi - lo);
  row = g_new (double, hi - lo);
  s = (Swipe) { lines + (gsize) lo * VFS495_LINE_WIDTH, VFS495_LINE_WIDTH, hi - lo, speed, row };
  rough_speed (&s, noise);

  /* a coarse search, in both directions: ridges look alike, so the wrong one matches too, but
   * less well ... */
  rows = lay_out (&s, coarse.step, &n_rows);
  if (!rows)
    goto no_motion;
  info->coverage = filter_rows (rows, n_rows, coarse.step, live, &n_live);
  track_rows (rows, 1, n_rows, live, n_live, &coarse, &forward);
  track_rows (rows + (gsize) (n_rows - 1) * VFS495_LINE_WIDTH, -1, n_rows, live, n_live, &coarse, &backward);
  if (backward.score > forward.score)
    {
      info->backward = TRUE;
      track = &backward;
      turn_round (&s);
      place_lines (&s, coarse.step);
    }
  g_debug ("lines %d-%d of %d, noise %.1f, %.0f px travelled; %d aux columns respond; match forwards %.2f, "
           "backwards %.2f", lo, hi, n, sqrt (noise), n_rows * coarse.step, n_live, forward.score, backward.score);
  correct_speed (&s, track, n_rows, coarse.step);

  /* ... then a fine one near what it found */
  for (int r = 0; r < n_rows; r++)
    if (track->match[r] >= MATCHED)
      {
        low = MIN (low, track->offset[r]);
        high = MAX (high, track->offset[r]);
      }
  if (low <= high)
    {
      fine.first_offset = MAX (FIRST_OFFSET, low - 1);
      fine.last_offset = MIN (LAST_OFFSET, high + 1);
    }
  g_free (rows);
  rows = lay_out (&s, fine.step, &n_rows);
  if (!rows)
    goto no_motion;
  info->coverage = filter_rows (rows, n_rows, fine.step, live, &n_live);
  track_rows (rows, 1, n_rows, live, n_live, &fine, track);
  correct_speed (&s, track, n_rows, fine.step);
  measure_region (&s, track, n_rows, info);
  speeds = describe_speed (&s);
  g_debug ("%d px, match %.2f, offset %d-%d; pixels per 100 lines:%s", (int) (n_rows * fine.step), track->score,
           low, high, speeds);

  print_rows (track, n_rows, &fine, &from, &to);
  for (int t = 0; t < s.n; t++)
    if (s.row[t] >= from && s.row[t] <= to)
      {
        if (first < 0)
          first = t;
        last = t + 1;
      }
  if (last - first < 2)
    goto no_motion;
  image = draw (&s, first, last, info);
  info->first_line = info->backward ? hi - last : lo + first;
  info->last_line = info->backward ? hi - first : lo + last;
  return image;

no_motion:
  g_set_error_literal (error, G_IO_ERROR, G_IO_ERROR_FAILED, "no usable motion in this swipe");
  return NULL;
}

/* A usable swipe stitches to ~200-500 rows. In daily use (September-October 2026) the prints of
 * 155, 160, 179 and 183 rows failed to match and one of 173 matched, against 1 in 6 failures
 * above 185 rows; asking for another swipe costs no attempt. 185 keeps the recorded test swipes
 * of 195-198 rows. */
#define MIN_ROWS           185
#define RESTING_STILL      0.9
#define RESTING_TRUSTED    10
#define MIN_COVERAGE       0.6
#define MAX_FAST           0.25

Vfs495SwipeVerdict
vfs495_swipe_verdict (const guint8 *image, const Vfs495AssembleInfo *info)
{
  if (info->region_lines == 0)
    return VFS495_SWIPE_TOO_SHORT;
  if (info->still_fraction >= RESTING_STILL && info->trusted < RESTING_TRUSTED)
    return VFS495_SWIPE_RESTING;
  if (info->coverage < MIN_COVERAGE)
    return VFS495_SWIPE_OFF_CENTRE;
  if (info->fast >= MAX_FAST)
    return VFS495_SWIPE_TOO_FAST;
  if (!image || info->rows < MIN_ROWS)
    return VFS495_SWIPE_TOO_SHORT;
  return VFS495_SWIPE_OK;
}

const char *
vfs495_swipe_verdict_name (Vfs495SwipeVerdict verdict)
{
  switch (verdict)
    {
    case VFS495_SWIPE_OK:
      return "ok";
    case VFS495_SWIPE_TOO_SHORT:
      return "too short";
    case VFS495_SWIPE_RESTING:
      return "finger resting";
    case VFS495_SWIPE_OFF_CENTRE:
      return "off centre";
    case VFS495_SWIPE_TOO_FAST:
      return "too fast";
    }
  return "?";
}
