package org.reactome.orthoinference;

import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.nio.file.Paths;
import java.util.*;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.gk.model.GKInstance;
import static org.gk.model.ReactomeJavaConstants.*;

import org.gk.model.InstanceDisplayNameGenerator;
import org.gk.model.ReactomeJavaConstants;
import org.gk.persistence.MySQLAdaptor;
import org.gk.schema.*;
import org.json.simple.JSONArray;
import org.json.simple.JSONObject;
import org.json.simple.parser.JSONParser;
import org.json.simple.parser.ParseException;

public class EWASInferrer {

	private static final Logger logger = LogManager.getLogger();
	private static MySQLAdaptor dba;
	static boolean altRefDbExists = false;
	private static String altRefDbId;
	private static GKInstance instanceEditInst;
	private static GKInstance ensgDbInst;
	private static GKInstance enspDbInst;
	private static GKInstance alternateDbInst;
	private static GKInstance uniprotDbInst;
	private static GKInstance speciesInst;
	private static Map<String, String[]> homologueMappings = new HashMap<>();
	private static Map<String, List<String>> ensgMappings = new HashMap<>();
	private static Map<String, GKInstance> referenceGeneProductIdenticals = new HashMap<>();
	private static Map<String,GKInstance> ewasIdenticals = new HashMap<>();
	private static Map<String,GKInstance> residueIdenticals = new HashMap<>();
	private static Map<String, List<String>> wormbaseMappings = new HashMap<>();
	private static Map<String, String> geneNameMappings = new HashMap<>();

	// Creates an array of inferred EWAS instances from the homologue mappings file (hsap_species_mapping.txt).
	@SuppressWarnings("unchecked")
	public static List<GKInstance> inferEWAS(GKInstance ewasInst) throws InvalidAttributeException, Exception
	{
		List<GKInstance> infEWASInstances = new ArrayList<>();
		// The reference entity is not guaranteed to carry an identifier. Without one there is nothing to look
		// up in the homologue mappings, so treat the EWAS as un-inferable rather than throwing. An empty
		// result is already handled by the caller, which returns a mock instance or null as appropriate.
		Object referenceEntityValue = ewasInst.getAttributeValue(referenceEntity);
		GKInstance referenceEntityInst = referenceEntityValue == null ? null : (GKInstance) referenceEntityValue;
		Object referenceEntityIdentifier = referenceEntityInst == null ? null : referenceEntityInst.getAttributeValue(identifier);
		if (referenceEntityIdentifier == null) {
			logger.warn("No reference entity identifier for " + ewasInst + " -- skipping EWAS inference");
			return infEWASInstances;
		}
		String referenceEntityId = referenceEntityIdentifier.toString();
		if (homologueMappings.get(referenceEntityId) != null)
		{
			// Iterate through the array of homologue mappings, attempting to infer EWAS instances for each.
			logger.info("EWAS homologue(s): " + Arrays.toString(homologueMappings.get(referenceEntityId)));
			for (String homologue : homologueMappings.get(referenceEntityId)) {
				logger.info("Homologue:" + homologue + "  Source:" + referenceEntityId);
				// Handles homologues formatted as either DB:ID or just ID
				String homologueSource = homologue.contains(":") ? homologue.split(":")[0] : "";
				String homologueId = homologue.contains(":") ? homologue.split(":")[1] : homologue;

				if (checkValidSpeciesProtein(homologueId)) {
					GKInstance infReferenceGeneProductInst;
					if (referenceGeneProductIdenticals.get(homologueId) == null) {
						logger.info("Creating ReferenceGeneProduct for " + homologue);
						infReferenceGeneProductInst = InstanceUtilities.createNewInferredGKInstance((GKInstance) ewasInst.getAttributeValue(referenceEntity));
						infReferenceGeneProductInst.addAttributeValue(identifier, homologueId);
						// Reference DB can differ between homologue mappings, but can be differentiated by the 'homologueSource' found in each mapping.
						// A homologue written as a bare ID (no "Prefix:" component) is a UniProt accession, which is the case for all PANTHER-derived
						// human orthopairs data. Any prefixed form belongs to the target species' own reference database, whatever that database is.
						boolean hasSourcePrefix = !homologueSource.isEmpty();
						GKInstance referenceDatabaseInst = hasSourcePrefix ? enspDbInst : uniprotDbInst;
						infReferenceGeneProductInst.addAttributeValue(referenceDatabase, referenceDatabaseInst);

						// Creates ReferenceDNASequence instance from ReferenceEntity
						List<GKInstance> inferredReferenceDNAInstances = createReferenceDNASequence(homologueId);
						infReferenceGeneProductInst.addAttributeValue(referenceGene, inferredReferenceDNAInstances);

						infReferenceGeneProductInst.addAttributeValue(species, speciesInst);
						String referenceGeneProductSource = hasSourcePrefix ? homologueSource.toUpperCase() : "UniProt";
						infReferenceGeneProductInst.setAttributeValue(_displayName, referenceGeneProductSource + ":" + homologueId);

						// GeneName value comes from UniProt's identifier mapping service.
						if (geneNameMappings.containsKey(homologueId)) {
							infReferenceGeneProductInst.addAttributeValue(geneName, geneNameMappings.get(homologueId));
						}

						logger.info("ReferenceGeneProduct instance created");
						infReferenceGeneProductInst = InstanceUtilities.checkForIdenticalInstances(infReferenceGeneProductInst, null);
						referenceGeneProductIdenticals.put(homologueId, infReferenceGeneProductInst);
					} else {
						logger.info("Orthologous ReferenceGeneProduct already exists");
						infReferenceGeneProductInst = referenceGeneProductIdenticals.get(homologueId);
					}
					// Creating inferred EWAS
					GKInstance infEWASInst = InstanceUtilities.createNewInferredGKInstance(ewasInst);
					infEWASInst.addAttributeValue(referenceEntity, infReferenceGeneProductInst);

					// Method for adding start/end coordinates. It is convoluted due to a quirk with assigning the name differently based on coordinate value (see infer_events.pl lines 1190-1192).
					// The name of the entity needs to be at the front of the 'name' array if the coordinate is over 1, and rearranging arrays in Java for this was a bit tricky.
					for (int startCoord : (Collection<Integer>) ewasInst.getAttributeValuesList(startCoordinate)) {
						infEWASInst.addAttributeValue(startCoordinate, startCoord);
					}
					for (int endCoord : (Collection<Integer>) ewasInst.getAttributeValuesList(endCoordinate)) {
						infEWASInst.addAttributeValue(endCoordinate, endCoord);
					}
					if (infEWASInst.getAttributeValue(startCoordinate) != null &&
						(int) infEWASInst.getAttributeValue(startCoordinate) > 1 ||
						infEWASInst.getAttributeValue(endCoordinate) != null &&
						(int) infEWASInst.getAttributeValue(endCoordinate) > 1) {

						List<String> infEWASInstNames = (ArrayList<String>) (ewasInst).getAttributeValuesList(name);
						infEWASInst.addAttributeValue(name, infEWASInstNames.get(0));
						infEWASInst.addAttributeValue(name, homologueId);
					} else {
						infEWASInst.addAttributeValue(name, homologueId);
					}

					// If the species-specific gene name was retrieved from UniProt's mapping service, it is added
					// as the primary name for the EWAS.
					if (geneNameMappings.containsKey(homologueId)) {
						List<String> ewasNames = infEWASInst.getAttributeValuesList(name);
						infEWASInst.setAttributeValue(name, geneNameMappings.get(homologueId));
						for (String ewasName : ewasNames) {
							infEWASInst.addAttributeValue(name, ewasName);
						}
					}
					// New display name is generated using the updated 'name' attribute
					infEWASInst.setAttributeValue(_displayName, InstanceDisplayNameGenerator.generateDisplayName(infEWASInst));

					// Infer residue modifications. This was another step where the name of an EWAS can change.
					// For this, it is based on the existence of the string 'phospho' in the name of the psiMod attribute.
					// If true, 'phospho-' is prepended to the EWAS' name attribute.
					List<GKInstance> infModifiedResidueInstances = new ArrayList<>();
					boolean phosFlag = true;
					for (GKInstance modifiedResidueInst : (Collection<GKInstance>) ewasInst.getAttributeValuesList(hasModifiedResidue)) {
						logger.info("Inferring ModifiedResidue: " + modifiedResidueInst);
						String infModifiedResidueDisplayName = "";
						GKInstance infModifiedResidueInst = InstanceUtilities.createNewInferredGKInstance(modifiedResidueInst);
						infModifiedResidueInst.addAttributeValue(referenceSequence, infReferenceGeneProductInst);
						infModifiedResidueDisplayName += infReferenceGeneProductInst.getDisplayName();
						for (int coordinateValue : (Collection<Integer>) modifiedResidueInst.getAttributeValuesList(coordinate)) {
							infModifiedResidueInst.addAttributeValue(coordinate, coordinateValue);
						}
						if (infModifiedResidueInst.getSchemClass().isValidAttribute(modification)) {
							for (GKInstance modifiedInst : (Collection<GKInstance>) modifiedResidueInst.getAttributeValuesList(modification)) {
								infModifiedResidueInst.addAttributeValue(modification, modifiedInst);
							}
							if (infModifiedResidueInst.getAttributeValue(modification) != null) {
								infModifiedResidueDisplayName += " " + ((GKInstance) infModifiedResidueInst.getAttributeValue(modification)).getDisplayName();
							}
						}
						// Update name depending on the presence of 'phospho' in the Psimod's name attribute
						GKInstance firstPsiModInst = (GKInstance) modifiedResidueInst.getAttributeValue(psiMod);
						if (phosFlag && firstPsiModInst.getAttributeValue(name).toString().contains("phospho")) {
							String phosphoName = "phospho-" + infEWASInst.getAttributeValue(name);
							List<String> ewasNames = (ArrayList<String>) infEWASInst.getAttributeValuesList(name);
							String originalName = ewasNames.remove(0);
							infEWASInst.setAttributeValue(name, phosphoName);
							// In the Perl version, this code block modifies the 'name' attribute to include 'phosopho-', but in the process it drops the other names contained. I believe this is unintentional.
							// This would mean attributes without the 'phospho- ' addition would retain their array of names, while attributes containing 'phospho-' would only contain a single name attribute.
							// I've assumed this is incorrect for the rewrite -- Instances that modify the name attribute to prepend 'phospho-' retain their name array. (Justin Cook 2018)
							infEWASInst.addAttributeValue(name, ewasNames);
							// The compartment attribute is not guaranteed to be populated; omit the
							// "[compartment]" suffix rather than throwing when it is absent.
							GKInstance phosphoCompartmentInst = null;
							if (ewasInst.getSchemClass().isValidAttribute(compartment)) {
								phosphoCompartmentInst = (GKInstance) ewasInst.getAttributeValue(compartment);
							}
							String phosphoDisplayName = phosphoName
									+ (phosphoCompartmentInst != null ? " [" + phosphoCompartmentInst.getDisplayName() + "]" : "");
							infEWASInst.setAttributeValue(_displayName, phosphoDisplayName);
							// This flag ensures the 'phospho-' is only prepended once.
							logger.info("Updated EWAS name to reflect phosphorylation. Original: " + originalName + ". Updated: " + phosphoName);
							phosFlag = false;
						}
						for (GKInstance psiModInst : (Collection<GKInstance>) modifiedResidueInst.getAttributeValuesList(psiMod)) {
							infModifiedResidueInst.addAttributeValue(psiMod, psiModInst);
						}
						if (infModifiedResidueInst.getAttributeValue(psiMod) != null) {
							infModifiedResidueDisplayName += " " + ((GKInstance) infModifiedResidueInst.getAttributeValue(psiMod)).getDisplayName();
						}
						infModifiedResidueInst.setAttributeValue(_displayName, modifiedResidueInst.getAttributeValue(_displayName));
						// Update name to reflect that coordinate values are taken from the reference species. This takes place after cache retrieval, since the name from DB won't contain updated name.
						if (modifiedResidueInst.getAttributeValue(coordinate) != null) {
							String newModifiedResidueDisplayName = modifiedResidueInst.getAttributeValue(_displayName).toString() + " (in " + EventsInferrer.refSpeciesName + ")";
							infModifiedResidueInst.setAttributeValue(_displayName, newModifiedResidueDisplayName);

						} else {
							if (infModifiedResidueInst.getSchemClass().isa(InterChainCrosslinkedResidue)) {
								infModifiedResidueInst.setDisplayName(infModifiedResidueDisplayName);
							}
						}
						// Database-checker gave errors related to missing 'secondReferenceSequence' and 'equivalentTo' attributes in InterChainCrosslinkedResidues
						// This was because they were never populated. This block is the fix.
						if (infModifiedResidueInst.getSchemClass().isa(InterChainCrosslinkedResidue)) {
							if (modifiedResidueInst.getAttributeValue(secondReferenceSequence) != null) {
								for (GKInstance secondRefSequenceInst : (Collection<GKInstance>) modifiedResidueInst.getAttributeValuesList(secondReferenceSequence)) {
									infModifiedResidueInst.addAttributeValue(secondReferenceSequence, secondRefSequenceInst);
								}
							}
							if (modifiedResidueInst.getAttributeValue("equivalentTo") != null) {
								for (GKInstance equivalentToInst : (Collection<GKInstance>) modifiedResidueInst.getAttributeValuesList("equivalentTo")) {
									infModifiedResidueInst.addAttributeValue("equivalentTo", equivalentToInst);
								}
							}
						}
						// Caching based on an instance's defining attributes. This reduces the number of 'checkForIdenticalInstance' calls, which slows things.
						String cacheKey = InstanceUtilities.getCacheKey((GKSchemaClass) infModifiedResidueInst.getSchemClass(), infModifiedResidueInst);
						if (residueIdenticals.get(cacheKey) != null) {
							infModifiedResidueInst = residueIdenticals.get(cacheKey);
						} else {
							infModifiedResidueInst = InstanceUtilities.checkForIdenticalInstances(infModifiedResidueInst, null);
							residueIdenticals.put(cacheKey, infModifiedResidueInst);
						}
						infModifiedResidueInstances.add(infModifiedResidueInst);
						logger.info("Successfully inferred ModifiedResidue");
					}
					infEWASInst.addAttributeValue(hasModifiedResidue, infModifiedResidueInstances);
					// Caching based on an instance's defining attributes. This reduces the number of 'checkForIdenticalInstance' calls, which slows things.
					String cacheKey = InstanceUtilities.getCacheKey((GKSchemaClass) infEWASInst.getSchemClass(), infEWASInst);
					if (ewasIdenticals.get(cacheKey) != null) {
						infEWASInst = ewasIdenticals.get(cacheKey);
					} else {
						infEWASInst = InstanceUtilities.checkForIdenticalInstances(infEWASInst, ewasInst);
						ewasIdenticals.put(cacheKey, infEWASInst);
					}

					infEWASInst = InstanceUtilities.addAttributeValueIfNecessary(infEWASInst, ewasInst, inferredFrom);
					dba.updateInstanceAttribute(infEWASInst, inferredFrom);
					ewasInst = InstanceUtilities.addAttributeValueIfNecessary(ewasInst, infEWASInst, inferredTo);
					dba.updateInstanceAttribute(ewasInst, inferredTo);
					logger.info("Successfully inferred EWAS instance for " + homologue + " homologue");
					infEWASInstances.add(infEWASInst);
				} else {
					logger.info("Gene ID corresponding to " + homologue + " not found in gene_protein_mapping file -- skipping EWAS inference");
				}
			}
		} else {
			logger.info("Could not infer EWAS, unable to find homologue for " + referenceEntityId);
        }
		logger.info("Total orthologous EWAS' created: " + infEWASInstances.size());
		return infEWASInstances;
	}

	/**
	 * Retrieve all Wormbase gene names that match the homologue Id.
	 * @param homologueId -- String homologue ID value from Orthopair file.
	 * @return -- List<String> of Wormbase gene names that correspond to the homologue ID.
	 */
	private static List<String> getWormbaseGeneNames(String homologueId) {
		List<String> geneNames = new ArrayList<>();
		for (String geneId : ensgMappings.get(homologueId)) {
			if (wormbaseMappings.containsKey(geneId)) {
				geneNames.addAll(wormbaseMappings.get(geneId));
			}
		}
		return geneNames;
	}

	// Homologous Protein IDs can exist in ${source}_${target}_mapping.txt but the corresponding Gene ID might not exist in ${target}_gene_protein_mapping.txt.
	// This is different from when we built Orthopairs files using Compara, since the homology mapping file was generated using IDs from the gene-protein file.
	// This function prevents a Null Exception from killing the entire Reaction's inference, rather than just the EWAS inference.
	private static boolean checkValidSpeciesProtein(String homologueId) {
		return ensgMappings.containsKey(homologueId);
	}

	// Creates ReferenceGeneSequence instance based on ENSG identifier mapped to protein. Creates an instance for the primary database and an alternate, if it exists.
	private static List<GKInstance> createReferenceDNASequence(String homologueId) throws Exception
	{
		List<GKInstance> referenceDNAInstances = new ArrayList<>();
		List<String> ensgIds = ensgMappings.get(homologueId);
		logger.info("Gene ID(s): " + ensgIds);
		for (String ensgId : ensgIds)
		{
			logger.info("Creating ReferenceDNASequence for " + ensgId);
			SchemaClass referenceDNAClass = dba.getSchema().getClassByName(ReferenceDNASequence);
			GKInstance referenceDNAInst = new GKInstance(referenceDNAClass);
			referenceDNAInst.setDbAdaptor(dba);
			referenceDNAInst.addAttributeValue(created, instanceEditInst);
			referenceDNAInst.addAttributeValue(identifier, ensgId);
			referenceDNAInst.addAttributeValue(referenceDatabase, ensgDbInst);
			referenceDNAInst.addAttributeValue(species, speciesInst);
			referenceDNAInst.setAttributeValue(_displayName, ensgDbInst.getDisplayName() + ":" + ensgId);
			referenceDNAInst = InstanceUtilities.checkForIdenticalInstances(referenceDNAInst, null);
			referenceDNAInstances.add(referenceDNAInst);
			if (altRefDbExists)
			{
				logger.info("Creating ReferenceDNASequence for " + ensgId + " using alternate reference database");
				GKInstance alternateRefDNAInst = new GKInstance(referenceDNAClass);
				alternateRefDNAInst.setDbAdaptor(dba);
				String altDbIdentifier = ensgId;
				if (altRefDbId != null)
				{
					altDbIdentifier = altDbIdentifier.replaceAll(altRefDbId, "");
				}
				alternateRefDNAInst.addAttributeValue(created, instanceEditInst);
				alternateRefDNAInst.addAttributeValue(identifier, altDbIdentifier);
				alternateRefDNAInst.addAttributeValue(referenceDatabase, alternateDbInst);
				alternateRefDNAInst.addAttributeValue(species, speciesInst);
				alternateRefDNAInst.setAttributeValue(_displayName, alternateDbInst.getAttributeValue(name) + ":" + ensgId);
				alternateRefDNAInst = InstanceUtilities.checkForIdenticalInstances(alternateRefDNAInst, null);
				referenceDNAInstances.add(alternateRefDNAInst);
			}
		}
		logger.info("Total ReferenceDNASequence instance(s) created: " + referenceDNAInstances.size());
		return referenceDNAInstances;
	}

	// These are setup functions called at the beginning of the 'inferEvent' script
	public static void setAdaptor(MySQLAdaptor dbAdaptor)
	{
		dba = dbAdaptor;
	}

	public static void setInstanceEdit(GKInstance instanceEditCopy)
	{
		instanceEditInst = instanceEditCopy;
	}

	// Sets the HashMap of species-specific homologue-identifier mappings
	public static void setHomologueMappingFile(Map<String, String[]> homologueMappingsCopy) { homologueMappings = homologueMappingsCopy; }

	// Read the species-specific ENSG gene-protein mappings, and create a Hashmap with the contents
	public static void readENSGMappingFile(String toSpecies, String pathToOrthopairs) throws IOException
	{
		String mappingFileName = toSpecies + "_gene_protein_mapping.tsv";
		String mappingFilePath = Paths.get(pathToOrthopairs, mappingFileName).toString();
		logger.info("Reading in " + mappingFilePath);
		FileReader fr = new FileReader(mappingFilePath);
		BufferedReader br = new BufferedReader(fr);

		String currentLine;
		while ((currentLine = br.readLine()) != null)
		{
			String[] tabSplit = currentLine.split("\t");
			String ensgKey = tabSplit[0].trim();
			// Some orthopairs gene-protein files contain proteins with no gene ID. Skip them, so that no
			// ReferenceDNASequence with an empty identifier (display name "ENSEMBL:") is created.
			if (ensgKey.isEmpty() || tabSplit.length < 2)
			{
				logger.warn("Skipping gene-protein mapping line with no gene ID or proteins: '" + currentLine + "'");
				continue;
			}
			String[] proteins = tabSplit[1].split(" ");
			for (String protein : proteins)
			{
				String proteinId = protein.contains(":") ? protein.split(":")[1] : protein;

				if (ensgMappings.get(proteinId) == null)
				{
					List<String> singleArray = new ArrayList<>();
					singleArray.add(ensgKey);
					ensgMappings.put(proteinId, singleArray);
				} else {
					ensgMappings.get(proteinId).add(ensgKey);
				}
			}
		}
		br.close();
		fr.close();
	}

	// Fetches Uniprot DB instance
	@SuppressWarnings("unchecked")
	public static void fetchAndSetUniprotDbInstance() throws Exception {
		Collection<GKInstance> uniprotDbInstances = (Collection<GKInstance>) dba.fetchInstanceByAttribute(ReferenceDatabase, name, "=", "UniProt");
		uniprotDbInst = uniprotDbInstances.iterator().next();
	}

	public static void fetchAndSetEnsemblDbInstance(String ensemblDatabaseType, String pathToRefDbConfig)
		throws Exception {

		GKInstance ensemblDbInst = fetchOrCreateEnsemblDbInstance(ensemblDatabaseType, pathToRefDbConfig);
		if (ensemblDbInst == null) {
			throw new IllegalStateException(
				"Unable to fetch EnsEMBL Reference Database for type: " + ensemblDatabaseType
			);
		}

		ensgDbInst = ensemblDbInst;
		enspDbInst = ensemblDbInst;
	}

	/**
	 * Creates (or reuses) the ReferenceDatabase instances for a species whose own reference database is
	 * described by a 'refdb' block in the species config, rather than by a central EnsEMBL division.
	 * @param speciesCode -- 4-letter species code, used to name the EnsEMBL Plants databases.
	 * @param refDbJSON -- the species' 'refdb' block.
	 */
	public static void createSpeciesReferenceDatabases(String speciesCode, JSONObject refDbJSON) throws Exception
	{
		enspDbInst = createSpeciesRefDb(speciesCode, refDbJSON, "access", "_PROTEIN");
		ensgDbInst = createSpeciesRefDb(speciesCode, refDbJSON, "ensg_access", "_GENE");
	}

	// Builds a ReferenceDatabase from a species' 'refdb' block. Unlike the historical plant implementation,
	// an existing identical instance is reused rather than a duplicate being stored on every run.
	private static GKInstance createSpeciesRefDb(String speciesCode, JSONObject refDbJSON, String accessKey, String ensemblSuffix) throws Exception
	{
		String dbName = ((JSONArray) refDbJSON.get("dbname")).get(0).toString().toUpperCase();
		GKInstance refDbInst = new GKInstance(dba.getSchema().getClassByName(ReferenceDatabase));
		refDbInst.setDbAdaptor(dba);
		refDbInst.addAttributeValue(created, instanceEditInst);
		refDbInst.addAttributeValue(name, dbName);
		if (dbName.equals("ENSEMBL")) {
			refDbInst.addAttributeValue(name, "ENSEMBL_" + speciesCode.toUpperCase() + ensemblSuffix);
		}
		Object urlValue = refDbJSON.get("url");
		if (urlValue != null) {
			refDbInst.addAttributeValue(url, urlValue);
		}
		Object accessUrlValue = refDbJSON.get(accessKey);
		if (accessUrlValue != null) {
			refDbInst.addAttributeValue(accessUrl, accessUrlValue);
		}
		refDbInst.setAttributeValue(_displayName, dbName);
		return InstanceUtilities.checkForIdenticalInstances(refDbInst, null);
	}

	// Create instance pertaining to any alternative reference DB for the species
	public static void createAlternateReferenceDBInstance(JSONObject altRefDbJSON) throws Exception
	{
		String altRefDbDisplayName = (String) ((JSONArray) altRefDbJSON.get("dbname")).get(0);
		if (refDbExistsInDb(altRefDbDisplayName)) {
			alternateDbInst = getRefDbFromDb(altRefDbDisplayName);
		} else {
			alternateDbInst = new GKInstance(dba.getSchema().getClassByName(ReferenceDatabase));
			alternateDbInst.setDbAdaptor(dba);
			alternateDbInst.addAttributeValue(created, instanceEditInst);
			alternateDbInst.addAttributeValue(name, altRefDbDisplayName);
			alternateDbInst.addAttributeValue(url, altRefDbJSON.get("url"));
			alternateDbInst.addAttributeValue(accessUrl, altRefDbJSON.get("access"));
			alternateDbInst.setAttributeValue(_displayName, altRefDbDisplayName);
			alternateDbInst = InstanceUtilities.checkForIdenticalInstances(alternateDbInst, null);
		}
		if (altRefDbJSON.get("alt_id") != null)
		{
			altRefDbId = (String) altRefDbJSON.get("alt_id");
		}
		altRefDbExists = true;
	}

	public static void setAltRefDbToFalse()
	{
		altRefDbExists = false;
	}

	// Sets the species instance for inferEWAS to use
	public static void setSpeciesInstance(GKInstance speciesInstCopy)
	{
		speciesInst = speciesInstCopy;
	}

	// Set the Wormbase gene names mapping file.
	public static void setWormbaseMappings(Map<String, List<String>> wormbaseMappingsCopy) {
		wormbaseMappings = wormbaseMappingsCopy;
	}

	public static void setGeneNameMappingFile(Map<String, String> geneNameMappingsCopy) {
		geneNameMappings = geneNameMappingsCopy;
	}

	private static boolean refDbExistsInDb(String refDbDisplayName) throws Exception {
		Collection<GKInstance> refDbInstances =
			dba.fetchInstanceByAttribute(ReferenceDatabase, _displayName, "=", refDbDisplayName);
		return refDbInstances != null && !refDbInstances.isEmpty();
	}

	private static GKInstance getRefDbFromDb(String refDbDisplayName) throws Exception {
		return (GKInstance) dba.fetchInstanceByAttribute(
			ReferenceDatabase, _displayName, "=", refDbDisplayName
		).iterator().next();
	}

	private static GKInstance fetchOrCreateEnsemblDbInstance(String ensemblDatabaseType, String pathToRefDbConfig)
		throws Exception {

		String ensemblRefDBDisplayName;
		if (ensemblDatabaseType.equals("main")) {
			ensemblRefDBDisplayName = "ENSEMBL";
		} else if (ensemblDatabaseType.equals("fungi")) {
			ensemblRefDBDisplayName = "ENSEMBL Fungi";
		} else if (ensemblDatabaseType.equals("protist")) {
			ensemblRefDBDisplayName = "ENSEMBL Protist";
		} else {
			throw new IllegalStateException(ensemblDatabaseType + " is not a valid EnsEMBL database type");
		}

		return refDbExistsInDb(ensemblRefDBDisplayName) ?
			getRefDbFromDb(ensemblRefDBDisplayName) :
			createRefDb(ensemblRefDBDisplayName, pathToRefDbConfig);
	}

	private static GKInstance createRefDb(String refDbDisplayName, String pathToRefDbConfig)
		throws Exception {

		JSONObject refDbJsonObject = getRefDBJSONObject(refDbDisplayName, pathToRefDbConfig);

		GKInstance refDbInstance = new GKInstance(fetchSchema().getClassByName(ReferenceDatabase));
		refDbInstance.setDbAdaptor(dba);
		refDbInstance.setAttributeValue(ReactomeJavaConstants.created, instanceEditInst);
		refDbInstance.setAttributeValue(ReactomeJavaConstants.accessUrl, refDbJsonObject.get("accessUrl"));
		refDbInstance.setAttributeValue("identifiersPrefix", refDbJsonObject.get("identifiersPrefix"));
		refDbInstance.setAttributeValue(ReactomeJavaConstants.resourceIdentifier,
			refDbJsonObject.get("resourceIdentifier"));
		refDbInstance.setAttributeValue(ReactomeJavaConstants.url, refDbJsonObject.get("url"));
		refDbInstance.setAttributeValue(ReactomeJavaConstants.name, Collections.singletonList(refDbDisplayName));
		InstanceDisplayNameGenerator.setDisplayName(refDbInstance);

		return refDbInstance;
	}

	private static JSONObject getRefDBJSONObject(String refDbDisplayName, String pathToRefDbConfig) {
		JSONParser parser = new JSONParser();
		JSONObject refDbsJsonObject;
		try {
			refDbsJsonObject = (JSONObject) parser.parse(new FileReader(pathToRefDbConfig));
		} catch (IOException | ParseException e) {
			throw new RuntimeException("Unable to read/parse JSON from " + pathToRefDbConfig, e);
		}
		return (JSONObject) refDbsJsonObject.get(refDbDisplayName);
	}

	private static Schema fetchSchema() {
		if (dba.getSchema() == null) {
			try {
				return dba.fetchSchema();
			} catch (Exception e) {
				throw new RuntimeException("Unable to fetch schema from " + dba, e);
			}
		}
		return dba.getSchema();
	}
}
