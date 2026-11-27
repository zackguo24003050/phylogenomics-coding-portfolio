/* Opt-in initialization for isolated fixed-topology MSC-I sensitivity tests. */
static void shape_test_init(stree_t * stree, FILE * fp_out)
{
  const char * path = getenv("BPP_SHAPE_INIT_FILE");
  if (!path || !*path) return;

  if (!opt_msci || opt_method != METHOD_00 || !opt_est_theta ||
      opt_linkedtheta != BPP_LINKEDTHETA_NONE || opt_datefile || opt_dem ||
      opt_migration)
    fatal("SHAPE_INIT requires undated A00 MSC-I with linked-none and estimated theta");

  unsigned int n = stree->tip_count + stree->inner_count;
  unsigned int i, j;
  double * theta = (double *)xcalloc(n, sizeof(double));
  double * tau = (double *)xcalloc(n, sizeof(double));
  int * seen_theta = (int *)xcalloc(n, sizeof(int));
  int * seen_tau = (int *)xcalloc(n, sizeof(int));
  FILE * fp = xopen(path, "r");
  char line[1024], kind[16], label[128], extra[16];
  unsigned long line_no = 0;
  while (fgets(line, sizeof(line), fp))
  {
    ++line_no;
    if (!strchr(line, '\n') && !feof(fp))
      fatal("SHAPE_INIT line too long at %lu", line_no);
    char * p = line;
    while (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n') ++p;
    if (!*p || *p == '#') continue;
    double value;
    if (sscanf(p, "%15s %127s %lf %15s", kind, label, &value, extra) != 3 ||
        !isfinite(value) || value <= 0)
      fatal("SHAPE_INIT invalid record at line %lu", line_no);
    unsigned int found = n;
    for (i = 0; i < n; ++i)
      if (stree->nodes[i]->label && !strcmp(label, stree->nodes[i]->label))
      {
        if (found != n) fatal("SHAPE_INIT ambiguous node label: %s", label);
        found = i;
      }
    if (found == n) fatal("SHAPE_INIT unknown node label: %s", label);
    if (!strcmp(kind, "theta"))
    {
      if (!stree->nodes[found]->has_theta || seen_theta[found])
        fatal("SHAPE_INIT duplicate or inactive theta: %s", label);
      seen_theta[found] = 1;
      theta[found] = value;
    }
    else if (!strcmp(kind, "tau"))
    {
      if (found < stree->tip_count || seen_tau[found])
        fatal("SHAPE_INIT duplicate or tip tau: %s", label);
      seen_tau[found] = 1;
      tau[found] = value;
    }
    else fatal("SHAPE_INIT unknown parameter kind: %s", kind);
  }
  if (ferror(fp)) fatal("SHAPE_INIT error reading %s", path);
  fclose(fp);

  for (i = 0; i < n; ++i)
  {
    snode_t * x = stree->nodes[i];
    if (x->has_theta && !seen_theta[i])
      fatal("SHAPE_INIT missing theta: %s", x->label);
    if (i >= stree->tip_count && !seen_tau[i])
      fatal("SHAPE_INIT missing tau: %s", x->label);
    if (seen_theta[i]) x->theta = theta[i];
    if (seen_tau[i]) x->tau = tau[i];
  }
  for (i = n; i < n + stree->hybrid_count; ++i)
  {
    snode_t * mirror = stree->nodes[i];
    if (!node_is_mirror(mirror) || !node_is_hybridization(mirror))
      fatal("SHAPE_INIT supports unidirectional MSC-I events only");
    mirror->tau = mirror->hybrid->tau;
    if ((!mirror->htau && mirror->parent->tau != mirror->tau) ||
        (!mirror->hybrid->htau &&
         mirror->hybrid->parent->tau != mirror->hybrid->tau))
      fatal("SHAPE_INIT violated tau-parent=no equality for %s", mirror->label);
  }
  for (i = 0; i < n + stree->hybrid_count; ++i)
  {
    snode_t * x = stree->nodes[i];
    if (!x->parent) continue;
    int equality_allowed = x->hybrid && !x->htau;
    if (x->parent->tau < x->tau ||
        (x->parent->tau == x->tau && !equality_allowed))
      fatal("SHAPE_INIT invalid age order at %s", x->label);
  }
  for (j = 0; j < 2; ++j)
  {
    FILE * out = j ? fp_out : stdout;
    fprintf(out, "\nSHAPE_INIT test-build-v1 loaded %s\n", path);
    for (i = 0; i < n + stree->hybrid_count; ++i)
    {
      snode_t * x = stree->nodes[i];
      fprintf(out, "SHAPE_INIT node=%u label=%s tau=%.17g theta=%.17g mirror=%d\n",
              i + 1, x->label, x->tau, x->theta,
              x->hybrid ? node_is_mirror(x) : 0);
    }
    fflush(out);
  }
  free(theta);
  free(tau);
  free(seen_theta);
  free(seen_tau);
}
