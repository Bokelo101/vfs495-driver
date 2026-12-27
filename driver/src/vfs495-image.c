#include "vfs495-image.h"

#include <openssl/evp.h>
#include <string.h>

#define FRAME   VFS495_FRAME_LEN
#define HEADER  VFS495_FRAME_HEADER

guint8 *
vfs495_frames_to_lines (const guint8 *plain, gsize len, const guint16 *descramble, int *n_lines,
                        Vfs495DecodeInfo *info)
{
  GByteArray *lines = g_byte_array_new ();
  guint frames = 0, gaps = 0, stray = 0;
  guint16 last_seq = 0;
  gsize i = 0;

  while (i + FRAME <= len)
    {
      if (plain[i] == 0x01 && plain[i + 1] == 0xfe)
        {
          guint8 line[VFS495_LINE_WIDTH];
          guint16 seq = (guint16) (plain[i + 2] | plain[i + 3] << 8);

          if (frames++ > 0 && seq != (guint16) (last_seq + 1))
            gaps++;
          last_seq = seq;
          for (int k = 0; k < VFS495_LINE_WIDTH; k++)
            line[descramble[k]] = plain[i + HEADER + k];
          g_byte_array_append (lines, line, VFS495_LINE_WIDTH);
          i += FRAME;
        }
      else
        {
          i++;
          stray++;
        }
    }
  g_debug ("decoded %u frames, %u sequence gaps, %u stray bytes", frames, gaps, stray);
  if (info)
    *info = (Vfs495DecodeInfo) { frames, gaps, stray };
  *n_lines = (int) (lines->len / VFS495_LINE_WIDTH);
  return g_byte_array_free (lines, FALSE);
}

guint8 *
vfs495_decrypt_stream (const guint8 *stream, gsize len, const guint8 key[32], const guint8 iv[16], gsize *plain_len,
                       GError **error)
{
  gsize usable = len - len % 16;
  guint8 *plain;
  EVP_CIPHER_CTX *ctx;
  int out_len = 0;
  gboolean ok;

  if (usable > G_MAXINT - 16)
    {
      g_set_error_literal (error, G_IO_ERROR, G_IO_ERROR_INVALID_DATA, "image stream too long");
      return NULL;
    }
  plain = g_malloc (usable + 16);
  ctx = EVP_CIPHER_CTX_new ();
  ok = ctx && EVP_DecryptInit_ex (ctx, EVP_aes_256_cbc (), NULL, key, iv) && EVP_CIPHER_CTX_set_padding (ctx, 0) &&
       EVP_DecryptUpdate (ctx, plain, &out_len, stream, (int) usable);
  EVP_CIPHER_CTX_free (ctx);
  if (!ok)
    {
      g_free (plain);
      g_set_error_literal (error, G_IO_ERROR, G_IO_ERROR_FAILED, "image decryption failed");
      return NULL;
    }
  *plain_len = (gsize) out_len;
  return plain;
}

guint8 *
vfs495_decode_stream (const guint8 *stream, gsize len, const guint8 key[32], const guint8 iv[16],
                      const guint16 *descramble, int *n_lines, Vfs495DecodeInfo *info, GError **error)
{
  gsize plain_len;
  g_autofree guint8 *plain = vfs495_decrypt_stream (stream, len, key, iv, &plain_len, error);

  if (!plain)
    return NULL;
  return vfs495_frames_to_lines (plain, plain_len, descramble, n_lines, info);
}

/* ---- the sensor without a finger ----------------------------------------------------------- */

#define DETECTION_TYPE     0x0018
#define DETECTION_LEN      338
#define DETECTION_PROFILE  18          /* the profile follows nine 16-bit parameters */

/*
 * A line's distance from the no-finger profile: the average over the main line's columns. On the
 * uneven sensor 32-line blocks without a finger measured 7.1-7.5 (pixel noise); ridges and
 * valleys are about 70 either side of the middle.
 */
#define WATCH_BLOCK        32
#define FINGER_LEVEL       14.0

gboolean
vfs495_profile_from_reading (const guint8 *reading, gsize len, Vfs495Profile *profile)
{
  static const guint8 zero[32];
  g_autofree guint8 *plain = NULL;
  gsize plain_len = 0;
  double total = 0;

  if (len != VFS495_READING_LEN)
    return FALSE;
  plain = vfs495_decrypt_stream (reading, len, zero, zero, &plain_len, NULL);
  if (!plain || plain_len != len)
    return FALSE;
  /* frames start 01 fe, the last one 01 01 */
  for (int line = 0; line < VFS495_READING_LINES; line++)
    if (plain[line * FRAME] != 0x01 || (plain[line * FRAME + 1] != 0xfe && plain[line * FRAME + 1] != 0x01))
      return FALSE;

  memset (profile, 0, sizeof *profile);
  for (int i = HEADER; i < FRAME; i++)
    {
      int sum = 0;

      for (int line = 0; line < VFS495_READING_LINES; line++)
        sum += plain[line * FRAME + i];
      profile->level[i] = (gint8) (sum / VFS495_READING_LINES - 128);
      if (i < HEADER + VFS495_MAIN_WIDTH)
        total += ABS (profile->level[i]);
    }
  profile->offset = total / VFS495_MAIN_WIDTH;
  return TRUE;
}

gboolean
vfs495_profile_set (const Vfs495Profile *profile, guint8 *arming, gsize len)
{
  /* 02, u16 line width, u16 line count, then fields: u16 type, u16 length, data */
  for (gsize i = 5; i + 4 <= len;)
    {
      guint type = arming[i] | arming[i + 1] << 8;
      guint n = arming[i + 2] | arming[i + 3] << 8;

      i += 4;
      if (n > len - i)
        return FALSE;
      if (type == DETECTION_TYPE && n == DETECTION_LEN)
        {
          memcpy (arming + i + DETECTION_PROFILE, profile->level, sizeof profile->level);
          return TRUE;
        }
      i += n;
    }
  return FALSE;
}

struct _Vfs495Watch
{
  EVP_CIPHER_CTX  *ctx;      /* carries the CBC state from one update to the next */
  Vfs495Profile    profile;
  gsize            used;     /* stream bytes decrypted */
  GByteArray      *plain;    /* decrypted bytes of a frame that is still incomplete */
  guint64          sum;      /* distances of the current block's lines */
  guint            in_block;
  Vfs495WatchState state;
};

Vfs495Watch *
vfs495_watch_new (const guint8 key[32], const guint8 iv[16], const Vfs495Profile *profile)
{
  Vfs495Watch *w = g_new0 (Vfs495Watch, 1);

  w->profile = *profile;
  w->plain = g_byte_array_new ();
  w->ctx = EVP_CIPHER_CTX_new ();
  if (!w->ctx || !EVP_DecryptInit_ex (w->ctx, EVP_aes_256_cbc (), NULL, key, iv) ||
      !EVP_CIPHER_CTX_set_padding (w->ctx, 0))
    g_clear_pointer (&w->ctx, EVP_CIPHER_CTX_free);  /* sees no lines: the time limit applies */
  return w;
}

void
vfs495_watch_free (Vfs495Watch *w)
{
  if (!w)
    return;
  EVP_CIPHER_CTX_free (w->ctx);
  if (w->plain->len)
    explicit_bzero (w->plain->data, w->plain->len);
  g_byte_array_unref (w->plain);
  g_free (w);
}

static void
watch_line (Vfs495Watch *w, const guint8 *frame)
{
  Vfs495WatchState *s = &w->state;

  for (int i = HEADER; i < HEADER + VFS495_MAIN_WIDTH; i++)
    w->sum += (guint) ABS (frame[i] - 128 - w->profile.level[i]);
  s->lines++;
  if (++w->in_block < WATCH_BLOCK)
    return;
  s->level = (double) w->sum / (WATCH_BLOCK * VFS495_MAIN_WIDTH);
  s->peak = MAX (s->peak, s->level);
  if (s->level >= FINGER_LEVEL)
    {
      if (s->last_finger == 0)
        s->first_finger = s->lines - WATCH_BLOCK;
      s->last_finger = s->lines;
    }
  w->sum = 0;
  w->in_block = 0;
}

void
vfs495_watch_update (Vfs495Watch *w, const guint8 *stream, gsize len, Vfs495WatchState *state)
{
  gsize i = 0;

  while (w->ctx && len - w->used >= 16)
    {
      guint8 buf[4096];
      gsize n = MIN (sizeof buf, len - w->used);
      int out = 0;

      n -= n % 16;
      if (!EVP_DecryptUpdate (w->ctx, buf, &out, stream + w->used, (int) n))
        {
          g_clear_pointer (&w->ctx, EVP_CIPHER_CTX_free);
          break;
        }
      w->used += n;
      g_byte_array_append (w->plain, buf, (guint) out);
      explicit_bzero (buf, sizeof buf);
    }
  /* the same framing as vfs495_frames_to_lines */
  while (i + FRAME <= w->plain->len)
    {
      const guint8 *p = w->plain->data + i;

      if (p[0] == 0x01 && p[1] == 0xfe)
        {
          watch_line (w, p);
          i += FRAME;
        }
      else
        {
          i++;
        }
    }
  if (i > 0)
    g_byte_array_remove_range (w->plain, 0, (guint) i);
  *state = w->state;
}
