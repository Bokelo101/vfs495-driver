/*
 * VFS495 swipe stream decoding: AES-256-CBC decryption with the key the host chose when
 * arming, then 272-byte frames (`01 fe <seq u16> <4 bytes>` + 264 pixels in sensor column
 * order), descrambled with the table from the command data file.
 */
#pragma once

#include <gio/gio.h>

#include "vfs495-assemble.h"

typedef struct
{
  guint frames;
  guint gaps;    /* breaks in the frame sequence numbers: frames lost on the way */
  guint stray;   /* bytes outside frames */
} Vfs495DecodeInfo;

/*
 * Returns n_lines x VFS495_LINE_WIDTH descrambled pixels (newly allocated), or NULL with error
 * set. descramble maps sensor column i to image column descramble[i]. info may be NULL.
 */
guint8 *vfs495_decode_stream (const guint8     *stream,
                              gsize             len,
                              const guint8      key[32],
                              const guint8      iv[16],
                              const guint16    *descramble,
                              int              *n_lines,
                              Vfs495DecodeInfo *info,
                              GError          **error);

/* the decrypted stream (newly allocated, *plain_len bytes), or NULL with error set */
guint8 *vfs495_decrypt_stream (const guint8 *stream,
                               gsize         len,
                               const guint8  key[32],
                               const guint8  iv[16],
                               gsize        *plain_len,
                               GError      **error);

/* the frames of an already decrypted stream, as vfs495_decode_stream returns them */
guint8 *vfs495_frames_to_lines (const guint8     *plain,
                                gsize             len,
                                const guint16    *descramble,
                                int              *n_lines,
                                Vfs495DecodeInfo *info);

/* ---- the sensor without a finger ------------------------------------------------------------
 *
 * Sensors differ in how even they read with no finger on them. The one this driver was developed
 * on reads about 122 in every column; another VFS495 of the same variant is off by 20 levels on
 * average and by up to 80. The sensor's finger detection compares its lines with a no-finger
 * profile in the arming command (the last 320 bytes of the type 0x0018 field). Left at zero,
 * meaning 128 everywhere, the uneven sensor sees a finger all the time.
 *
 * The setup already takes a no-finger reading (the 21-line program, sent with an all-zero image
 * key) with the same registers and column table as the arming program. The profile is computed
 * from it as HP's scsSensorSendGetFingerprint_V4 does: the average of each column minus 128.
 */
#define VFS495_FRAME_LEN      272      /* 8 bytes of header, 264 pixels in sensor column order */
#define VFS495_FRAME_HEADER   8
#define VFS495_READING_LINES  21
#define VFS495_READING_LEN    (VFS495_READING_LINES * VFS495_FRAME_LEN)

typedef struct
{
  gint8  level[VFS495_FRAME_LEN]; /* column average minus 128, at the column's place in a frame */
  double offset;                  /* average distance of the main line's columns from 128 */
} Vfs495Profile;

/* the profile from the data of a no-finger reading; FALSE if it is not one */
gboolean vfs495_profile_from_reading (const guint8  *reading,
                                      gsize          len,
                                      Vfs495Profile *profile);

/* put the profile into an arming command; FALSE if the command has no detection field */
gboolean vfs495_profile_set (const Vfs495Profile *profile,
                             guint8              *arming,
                             gsize                len);

/*
 * Follows a swipe stream while it arrives, to tell when the finger has left. The sensor ends a
 * stream by itself 400 ms (1200 lines) after that; the driver stops it when it has not done so
 * after VFS495_LIFTED_LINES.
 */
#define VFS495_LIFTED_LINES   1800     /* 0.6 s */

typedef struct _Vfs495Watch Vfs495Watch;

typedef struct
{
  guint  lines;         /* lines so far */
  guint  first_finger;  /* lines [first_finger, last_finger) had a finger; both 0 if none had */
  guint  last_finger;
  double peak;          /* highest and latest distance from the no-finger profile, in levels */
  double level;
} Vfs495WatchState;

Vfs495Watch *vfs495_watch_new    (const guint8         key[32],
                                  const guint8         iv[16],
                                  const Vfs495Profile *profile);
void         vfs495_watch_free   (Vfs495Watch *w);

/* stream: everything received so far; only the part not seen before is looked at */
void         vfs495_watch_update (Vfs495Watch      *w,
                                  const guint8     *stream,
                                  gsize             len,
                                  Vfs495WatchState *state);

G_DEFINE_AUTOPTR_CLEANUP_FUNC (Vfs495Watch, vfs495_watch_free)
