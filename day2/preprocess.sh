#!/usr/bin/bash
source ~/.bashrc
conda activate /home/qianrt/soft/anaconda/build/envs/pdbtools

usage() {
    echo "Usage: $0 JOB_NAME [--ph PH] [--ligand lig_fname]"
    echo "  JOB_NAME           (required) Your job name"
    echo "  --ph PH            (optional) environment pH value, defaults to 7.4"
    echo "  --ligand LIG_FNAME (optional) MOL2 file name of your ligand, defaults to None"
    exit 0
}


if [[ "$1" == "-h" || "$1" == "--help" ]]; then
    usage
fi

jobname=$1
if [ -z "$jobname" ]; then
    echo "Error: JOB_NAME is required"
    usage
fi
shift

ph=7.4
ligand='None'
while [[ $# -gt 0 ]]; do
    case $1 in
        --ph)
            ph=$2
            shift 2 ;;
        --ligand)
            ligand=$2
            shift 2;;
        *)
            echo "Unknown option: $1"
            usage ;;
    esac
done


cp ${jobname}.pdb ${jobname}_old.pdb

sed -i "/^ANISOU/d" ${jobname}.pdb
# extract crystal water
sed -i "s/  O   HOH /  OH2 TIP3/" ${jobname}.pdb
if grep -q TIP3 ${jobname}.pdb; then
    grep TIP3 ${jobname}.pdb > watx.pdb
    sed -i "/ TIP3/d" ${jobname}.pdb
fi

sed -i "s/\s\+$//" ${jobname}.pdb  # remove spaces at the end of lines
sed -i "/^TER$/d" ${jobname}.pdb  # remove all TER
sed -i "/^TER\s\+\S/d" ${jobname}.pdb  # remove all "TER text"

# pdb_chainxseg ${jobname}.pdb > tmp
pdb_reatom ${jobname}.pdb | pdb_reres > tmp
mv tmp ${jobname}.pdb

if [ -f watx.pdb ]; then
    pdb_reatom watx.pdb | pdb_reres > tmp
    mv tmp watx.pdb
fi

# Update aa state
python -u aa_state.py ${jobname}.pdb --with-ph $ph --ligand $ligand


sed -i "s/HETATM/ATOM  /" ${jobname}.pdb
sed -i "s/HETATM/ATOM  /" watx.pdb
sed -i "s/  CD1 ILE/  CD  ILE/" ${jobname}.pdb
sed -Ei "s/^(.{12}) OXT/\1 OT1/" ${jobname}.pdb
sed -Ei "s/^(.{12})OCT1/\1 OT1/" ${jobname}.pdb
sed -Ei "s/^(.{12})OCT2/\1 OT2/" ${jobname}.pdb
sed -Ei "s/^(.{17})AIX/\1AMP/" ${jobname}.pdb

for aa in PRO GLY ALA ARG ASN ASP CYS CYM GLN GLU HSE HSD HSP ILE LEU LYS MET PHE SER THR TRP TRP TYR VAL
do
    sed -i "s/  H   ${aa}/  HN  ${aa}/" ${jobname}.pdb
done

for aa in GLY
do
    sed -i "s/  HA2 ${aa}/  HA1 ${aa}/" ${jobname}.pdb
    sed -i "s/  HA3 ${aa}/  HA2 ${aa}/" ${jobname}.pdb
done

for aa in PRO ARG ASN ASP CYS CYM GLN GLU HSD HSE HSP LEU LYS MET PHE SER TRP TYR
do
    sed -i "s/  HB2 ${aa}/  HB1 ${aa}/" ${jobname}.pdb
    sed -i "s/  HB3 ${aa}/  HB2 ${aa}/" ${jobname}.pdb
done

for aa in PRO ARG GLN GLU LYS MET
do
    sed -i "s/  HG2 ${aa}/  HG1 ${aa}/" ${jobname}.pdb
    sed -i "s/  HG3 ${aa}/  HG2 ${aa}/" ${jobname}.pdb
done

for aa in CYS CYM SER
do
    sed -i "s/  HG  ${aa}/  HG1 ${aa}/" ${jobname}.pdb
done

for aa in ILE
do
    sed -i "s/ HG12 ${aa}/ HG11 ${aa}/" ${jobname}.pdb
    sed -i "s/ HG13 ${aa}/ HG12 ${aa}/" ${jobname}.pdb
done

for aa in PRO ARG LYS
do
    sed -i "s/  HD2 ${aa}/  HD1 ${aa}/" ${jobname}.pdb
    sed -i "s/  HD3 ${aa}/  HD2 ${aa}/" ${jobname}.pdb
done

for aa in LYS
do
    sed -i "s/  HE2 ${aa}/  HE1 ${aa}/" ${jobname}.pdb
    sed -i "s/  HE3 ${aa}/  HE2 ${aa}/" ${jobname}.pdb
done



pdb_splitchain ${jobname}.pdb

# add END indicator
for i in ${jobname}* watx.pdb;
do
    # file exist and is pdb file
    if [[ -f $i && -n $(echo "$i" | grep -E "\.pdb$") ]]; then
        # file filter
        if [[ $i != ${jobname}.pdb && $i != $0 && $i != ${jobname}_old.pdb ]]; then
            eof=$(tail -n 1 $i)
            if [ "$eof" != 'END' ]; then
                echo 'END' >> $i
            fi
            new=$(echo $i|awk '{print tolower($i)}')
            if [ "$i" != "$new" ]; then
                mv $i $new
            fi
        fi
    fi
done

conda deactivate
conda activate /home/qianrt/soft/anaconda/build/envs/omm800
python -u ss_bond_finder.py ${jobname}.pdb
conda deactivate
