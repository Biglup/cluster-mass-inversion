import { fit, type Profile } from '@biglup/cluster-mass-inversion';

/** A ratio above one means lower posterior spread in the joint fit. */
export async function compare(profile: Profile): Promise<number[]> {
  const { lens, joint } = await fit(profile);
  return lens.density.map((bin, i) => bin.sd / joint.density[i].sd);
}
