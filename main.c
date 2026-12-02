#include <stdio.h>
#include <string.h>
#include <stdlib.h>

#include "mp.h"
#include "str.h"
#include "hash.h"
#include "utils.h"
#include "str_hash.h"

typedef struct {
	int gid;
	int cnt;
	int bin_x;
	int bin_y;
	int bin_idx;
	int blank;
} bin_t;

MP_DEF (bin, bin_t);

static int
cmp (const void * a, const void * b)
{
	bin_t * pa = (bin_t *) a;
	bin_t * pb = (bin_t *) b;

	if (pa->bin_x < pb->bin_x)
		return -1;
	if (pa->bin_x > pb->bin_x)
		return 1;

	if (pa->bin_y < pb->bin_y)
		return -1;
	if (pa->bin_y > pb->bin_y)
		return 1;

	if (pa->gid < pb->gid)
		return -1;
	else
		return 1;
}

static int
usage (void)
{
	fprintf (stderr, "\n");
	fprintf (stderr, "Usage:   gem2mtx [options] <in.gem> <bin.size>\n");
	fprintf (stderr, "Version: v2.0\n");
	fprintf (stderr, "Options: -s  STR  sample name (default: stereoseq)\n");
	fprintf (stderr, "         -o  STR  output directory (default: ./)\n");
	fprintf (stderr, "\n");
}

int
main (int argc, char * argv[])
{
	if (argc < 3)
		return usage ();

	char line[4096];
	char file[4096];
	char gene[4096];
	char in_gem[4096];
	char spl_name[4096];
	char out_dir[4096];
	char * ch;
	int bin_size;
	int i;
	int x, y;
	int copt;
	int xmin, ymin;
	int xmax, ymax;
	int pre_gid;
	int pre_x;
	int pre_y;
	int64_t n_targets;
	gzFile out;
	str_t s;
	str_hash_t * gene_set;
	gzFile in;
	bin_t * ptr;
	bin_t * tgt;
	mp_t(bin) * datas;
	xh_item_t * xh_ptr;

	strcpy (spl_name, "stereoseq");
	strcpy (out_dir, ".");
	while ((copt = getopt(argc,argv,"s:o:fS")) != -1) {
		if (copt == 's') {
			strcpy (spl_name, optarg);
			for (ch=spl_name; *ch!='\0'; ++ch)
				if (*ch == '_') {
					fprintf (stderr, "'_' not allowed in sample name, auto changed to '-'");
					*ch = '-';
				}
		} else if (copt == 'o')
			strcpy (out_dir, optarg);
	}

	if (optind >= argc)
		err_mesg ("fail to get gem file!");
	else
		strcpy (in_gem, argv[optind++]);

	if (optind >= argc)
		err_mesg ("fail to get bin size!");
	else
		bin_size = atoi (argv[optind++]);

	gene_set = str_hash_init ();
	datas = mp_init (bin, NULL);

	ckcreate_dir (out_dir);

	in = ckgzopen (in_gem, "r");
	while (gzgets(in,line,4096))
		if (line[0] != '#')
			break;
	xmin = ymin = INT_MAX;
	xmax = ymax = INT_MIN;
	while (gzgets(in,line,4096)) {
		sscanf (line, "%*s %d %d", &x, &y);
		if (x < xmin) xmin = x;
		if (x > xmax) xmax = x;
		if (y < ymin) ymin = y;
		if (y > ymax) ymax = y;
	}
	gzclose (in);

	printf ("x: %d - %d\n", xmin, xmax);
	printf ("y: %d - %d\n", ymin, ymax);

	in = ckgzopen (in_gem, "r");
	while (gzgets(in,line,4096))
		if (line[0] != '#')
			break;
	while (gzgets(in,line,4096)) {
		ptr = mp_alloc (bin, datas);
		sscanf (line, "%s %d %d %d", gene, &x, &y, &ptr->cnt);
		ptr->bin_x = (x - xmin) / bin_size + 1;
		ptr->bin_y = (y - ymin) / bin_size + 1;

		s.s = gene; s.l = strlen(gene);
		xh_ptr = str_hash_add3 (gene_set, &s);
		ptr->gid = xh_ptr->id;
	}
	gzclose (in);
	printf ("gene counts: %ld\n", xh_set_cnt(gene_set));

	mp_std_sort (bin, datas, cmp);

	n_targets = 0;
	ptr = mp_at (bin, datas, 0);
	tgt = mp_at (bin, datas, n_targets++);
	pre_gid   = ptr->gid;
	pre_x = ptr->bin_x;
	pre_y = ptr->bin_y;

	printf ("number of items before binning: %ld\n", datas->n);
	for (i=1; i<datas->n; ++i) {
		ptr = mp_at (bin, datas, i);
		if (ptr->gid   != pre_gid
		 || ptr->bin_x != pre_x
		 || ptr->bin_y != pre_y) {
			pre_gid = ptr->gid;
			pre_x   = ptr->bin_x;
			pre_y   = ptr->bin_y;

			if (n_targets < i) {
				tgt = mp_at (bin, datas, n_targets++);
				memcpy (tgt, ptr, sizeof(bin_t));
			}
		} else {
			tgt->cnt += ptr->cnt;
		}
	}
	printf ("number of items after binning: %ld\n", n_targets);
	datas->n = n_targets;

	int n_bins = 0;
	sprintf (file, "%s/barcodes.tsv.gz", out_dir);
	out = ckgzopen (file, "w");
	ptr = mp_at (bin, datas, 0);
	pre_x = ptr->bin_x;
	pre_y = ptr->bin_y;
	for (i=1; i<n_targets; ++i) {
		ptr = mp_at (bin, datas, i);
		if (ptr->bin_x != pre_x
		 || ptr->bin_y != pre_y) {
			gzprintf (out, "%s_%d_%d\n", spl_name, pre_x, pre_y);
			pre_x = ptr->bin_x;
			pre_y = ptr->bin_y;
			++n_bins;
		}
		ptr->bin_idx = n_bins;
	}
	++n_bins;
	gzprintf (out, "%s_%d_%d\n", spl_name, pre_x, pre_y);
	gzclose (out);
	printf ("number of bins: %d\n", n_bins);

	str_t * gs;
	sprintf (file, "%s/features.tsv.gz", out_dir);
	out = ckgzopen (file, "w");
	xh_set_key_iter_init (xstr, gene_set);
	while ((gs=xh_set_key_iter_next(xstr,gene_set)) != NULL)
		gzprintf (out, "%s\n", gs->s);
	gzclose (out);

	sprintf (file, "%s/matrix.mtx.gz", out_dir);
	out = ckgzopen (file, "w");
	gzprintf (out, "%%%%MatrixMarket matrix coordinate real general\n");
	gzprintf (out, "%%\n");
	gzprintf (out, "%lu %d %ld\n", xh_set_cnt(gene_set), n_bins, n_targets);
	for (i=0; i<n_targets; ++i) {
		ptr = mp_at (bin, datas, i);
		gzprintf (out, "%d %d %d\n", ptr->gid+1, ptr->bin_idx+1, ptr->cnt);
	}
	gzclose (out);

	return 0;
}
